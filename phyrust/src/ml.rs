use crate::{data::Patterns, tree::Tree};
use nalgebra::{Matrix4, Vector4};
use rayon::prelude::*;
use std::sync::{
    atomic::{AtomicUsize, Ordering},
    Arc,
};
type Matrix = Matrix4<f64>;
type Vector = Vector4<f64>;

static DNA_CACHE_CONCURRENCY: AtomicUsize = AtomicUsize::new(0);

pub(crate) struct DnaCacheScope(usize);

impl DnaCacheScope {
    pub(crate) fn enter(active: usize) -> Self {
        let n = active.max(1);
        DNA_CACHE_CONCURRENCY.fetch_add(n, Ordering::Relaxed);
        Self(n)
    }
}

impl Drop for DnaCacheScope {
    fn drop(&mut self) {
        DNA_CACHE_CONCURRENCY.fetch_sub(self.0, Ordering::Relaxed);
    }
}

type ScoreBuf = (Vec<[f64; 4]>, Vec<f64>);

thread_local! {
    static DNA_SCRATCH: std::cell::RefCell<(Vec<f64>, Vec<f64>, Vec<f64>)> =
        const { std::cell::RefCell::new((Vec::new(), Vec::new(), Vec::new())) };
    // Reusable per-depth partial buffers for zero-allocation `score_flat` (avoids
    // glibc mmap/munmap TLB shootdowns on large alignments like 127k-site yeast).
    static SCORE_STACK: std::cell::RefCell<Vec<ScoreBuf>> =
        const { std::cell::RefCell::new(Vec::new()) };
    static EDGE_TMP: std::cell::RefCell<Vec<[f64; 4]>> =
        const { std::cell::RefCell::new(Vec::new()) };
}

pub(crate) struct FlatDna {
    // Row-major by taxon: rows[taxon * n_sites + site] in 0..16
    rows: Vec<u8>,
    weights: Vec<f64>,
    n_sites: usize,
}

impl FlatDna {
    pub(crate) fn from_patterns(d: &Patterns) -> Self {
        let n_sites = d.columns.len();
        let mut rows = vec![0u8; d.n * n_sites];
        let mut weights = Vec::with_capacity(n_sites);
        for (j, (col, w)) in d.columns.iter().enumerate() {
            weights.push(*w as f64);
            for (t, &mask) in col.iter().enumerate() {
                rows[t * n_sites + j] = (mask & 15) as u8;
            }
        }
        Self {
            rows,
            weights,
            n_sites,
        }
    }

    #[inline]
    fn row(&self, taxon: usize) -> &[u8] {
        let start = taxon * self.n_sites;
        &self.rows[start..start + self.n_sites]
    }
}

#[derive(Clone)]
pub struct Model {
    pub pi: Vector,
    pub rates: [f64; 6],
    pub alpha: Option<f64>,
    pub pinv: Option<f64>,
    pub opt_freqs: bool,
    groups: &'static [&'static [usize]],
    lambda: Vector,
    left_ev: Matrix,
    right_ev: Matrix,
}
impl Model {
    pub fn new(name: &str, data: &Patterns) -> Self {
        let alpha = name.contains("+G4").then_some(1.);
        let pinv = name.contains("+I").then_some(0.1);
        let opt_freqs = name.split('+').skip(1).any(|m| m == "FO");
        let name = name.split('+').next().unwrap();
        let mut pi = Vector::repeat(0.25);
        if opt_freqs
            || matches!(
                name,
                "HKY85" | "GTR" | "F81" | "TN93" | "K81UF" | "TIM2" | "TIM3" | "TVM"
            )
        {
            let mut counts = Vector::zeros();
            for (col, w) in &data.columns {
                for b in col {
                    if b.is_power_of_two() {
                        counts[b.trailing_zeros() as usize] += *w as f64;
                    }
                }
            }
            // Keep the generator irreducible even when a base is absent.
            counts.apply(|x: &mut f64| *x = x.max(1e-6));
            pi = counts / counts.sum();
        }
        // Upper-triangle rate order: 0=AC, 1=AG, 2=AT, 3=CG, 4=CT, 5=GT (= 1.0 reference).
        let groups: &'static [&'static [usize]] = match name {
            "JC69" | "F81" => &[],
            "K80" | "HKY85" => &[&[1, 4]],
            "K81" | "K81UF" => &[&[1, 4], &[2, 3]],
            "TN93" => &[&[1], &[4]],
            "TIM2" => &[&[0, 2], &[1], &[4]],
            "TIM3" => &[&[0, 3], &[1], &[4]],
            "TVM" => &[&[0], &[2], &[3], &[1, 4]],
            "SYM" | "GTR" => &[&[0], &[1], &[2], &[3], &[4]],
            _ => &[&[1, 4]],
        };
        let mut model = Self {
            pi,
            alpha,
            pinv,
            opt_freqs,
            rates: [1.; 6],
            groups,
            lambda: Vector::zeros(),
            left_ev: Matrix::identity(),
            right_ev: Matrix::identity(),
        };
        model.decompose();
        model
    }
    fn decompose(&mut self) {
        let mut sym = Matrix::zeros();
        let root = self.pi.map(f64::sqrt);
        for ((i, j), r) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
            .into_iter()
            .zip(self.rates)
        {
            let off = r * root[i] * root[j];
            sym[(i, j)] = off;
            sym[(j, i)] = off;
            sym[(i, i)] -= r * self.pi[j];
            sym[(j, j)] -= r * self.pi[i];
        }
        let scale = -self.pi.dot(&sym.diagonal());
        let eig = (sym / scale).symmetric_eigen();
        let mut left = Matrix::zeros();
        let mut right = Matrix::zeros();
        for i in 0..4 {
            for k in 0..4 {
                left[(i, k)] = eig.eigenvectors[(i, k)] / root[i];
                right[(k, i)] = eig.eigenvectors[(i, k)] * root[i];
            }
        }
        self.lambda = eig.eigenvalues;
        self.left_ev = left;
        self.right_ev = right;
    }
    pub fn transition(&self, t: f64) -> Matrix {
        if cfg!(feature = "reference") {
            let mut q = Matrix::zeros();
            for ((i, j), r) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
                .into_iter()
                .zip(self.rates)
            {
                q[(i, j)] = r * self.pi[j];
                q[(j, i)] = r * self.pi[i];
            }
            for i in 0..4 {
                q[(i, i)] = -q.row(i).sum();
            }
            let scale = -self.pi.dot(&q.diagonal());
            return (q * (t / scale)).exp();
        }
        let exp = self.lambda.map(|l| (l * t).exp());
        let mut scaled = self.left_ev;
        for k in 0..4 {
            scaled.column_mut(k).scale_mut(exp[k]);
        }
        let mut p = scaled * self.right_ev;
        for v in p.iter_mut() {
            *v = v.max(0.);
        }
        p
    }
    fn rate_index(&self, i: usize) -> usize {
        self.groups[i][0]
    }
    fn set(&mut self, i: usize, x: f64) {
        for &idx in self.groups[i] {
            self.rates[idx] = x;
        }
        self.decompose();
    }
    fn set_freq(&mut self, k: usize, val: f64) {
        let clamped = val.clamp(1e-4, 0.999);
        let old_other = (1.0 - self.pi[k]).max(1e-9);
        let new_other = 1.0 - clamped;
        let ratio = new_other / old_other;
        for i in 0..4 {
            if i == k {
                self.pi[i] = clamped;
            } else {
                self.pi[i] = (self.pi[i] * ratio).max(1e-4);
            }
        }
        self.pi /= self.pi.sum();
        self.decompose();
    }
    fn scale_free_rates(&mut self, factor: f64) {
        for group in self.groups {
            for &idx in *group {
                self.rates[idx] = (self.rates[idx] * factor).clamp(1e-3, 100.0);
            }
        }
        self.decompose();
    }
    fn optimize_params(&mut self, tree: &Tree, flat: &FlatDna, n: usize, coarse: bool) -> f64 {
        let mut cur = tree.score_flat(flat, self, n);
        let start = cur;
        let complex = self.groups.len() >= 3 || self.opt_freqs;
        let (tol, max_iter, max_cycles, stop_gain) = if coarse {
            (1e-3, 14, if complex { 2 } else { 1 }, 5e-2)
        } else {
            (2e-4, 16, if complex { 3 } else { 1 }, 5e-3)
        };
        for _ in 0..max_cycles {
            let before = cur;
            for i in 0..self.groups.len() {
                let x = self.rates[self.rate_index(i)];
                let opt = maximize_local(x, 0.01, 100., tol, max_iter, |v| {
                    let mut trial = self.clone();
                    trial.set(i, v);
                    tree.score_flat(flat, &trial, n)
                });
                self.set(i, opt);
            }
            if self.groups.len() >= 2 {
                // Jointly rescale all free rate groups relative to the fixed reference rate(s),
                // eliminating coordinate-descent zig-zagging on GTR, SYM, TVM, TIM2, TIM3, TN93, K81.
                let opt_s = maximize_local(1.0, 0.02, 50.0, tol, max_iter, |s| {
                    let mut trial = self.clone();
                    trial.scale_free_rates(s);
                    tree.score_flat(flat, &trial, n)
                });
                self.scale_free_rates(opt_s);
            }
            if self.opt_freqs {
                for k in 0..4 {
                    let x = self.pi[k];
                    let opt = maximize_local(x, 1e-4, 0.98, tol, max_iter, |v| {
                        let mut trial = self.clone();
                        trial.set_freq(k, v);
                        tree.score_flat(flat, &trial, n)
                    });
                    self.set_freq(k, opt);
                }
            }
            self.optimize_mixture(tree, flat, n, tol, max_iter);
            cur = tree.score_flat(flat, self, n);
            if cur - before < stop_gain {
                break;
            }
        }
        cur - start
    }
}

// Quantiles of a unit-scale gamma. Integrating x*f_alpha(x)/alpha
// over a bin gives the increment of the shape-(alpha+1) CDF.
pub fn gamma_means(alpha: f64) -> [f64; 4] {
    // A branch sweep reuses the same shape. Never round the optimizer's input.
    thread_local! {
        static LAST: std::cell::Cell<Option<(u64, [f64; 4])>> = const { std::cell::Cell::new(None) };
    }
    LAST.with(|last| {
        if let Some((bits, values)) = last.get() {
            if bits == alpha.to_bits() {
                return values;
            }
        }
        let values = compute_gamma_means(alpha);
        last.set(Some((alpha.to_bits(), values)));
        values
    })
}

fn compute_gamma_means(alpha: f64) -> [f64; 4] {
    use statrs::function::gamma::gamma_lr;
    let mut means = [0.; 4];
    let mut prev = 0.;
    for (i, v) in means.iter_mut().enumerate() {
        let next = if i == 3 {
            1.
        } else {
            let (mut lo, mut hi) = (0., 4. * alpha + 8.);
            for _ in 0..80 {
                let mid = (lo + hi) * 0.5;
                if gamma_lr(alpha, mid) < (i + 1) as f64 / 4. {
                    lo = mid
                } else {
                    hi = mid
                }
            }
            gamma_lr(alpha + 1., hi)
        };
        *v = 4. * (next - prev);
        prev = next;
    }
    means
}
impl Model {
    pub fn classes(&self) -> Vec<(f64, f64)> {
        let mut rates = self
            .alpha
            .map(|a| gamma_means(a).to_vec())
            .unwrap_or_else(|| vec![1.]);
        let variable = 1. - self.pinv.unwrap_or(0.);
        let weight = variable / rates.len() as f64;
        let mut out: Vec<_> = rates.drain(..).map(|r| (r / variable, weight)).collect();
        if variable < 1. {
            out.push((0., 1. - variable))
        }
        out
    }
    fn optimize_mixture(
        &mut self,
        tree: &Tree,
        flat: &FlatDna,
        n: usize,
        tol: f64,
        max_iter: usize,
    ) {
        if let Some(alpha) = self.alpha {
            self.alpha = Some(maximize_local(alpha, 0.1, 50., tol, max_iter, |v| {
                let mut m = self.clone();
                m.alpha = Some(v);
                tree.score_flat(flat, &m, n)
            }));
        }
        if let Some(p) = self.pinv {
            let score = |v| {
                let mut m = self.clone();
                m.pinv = Some(v);
                tree.score_flat(flat, &m, n)
            };
            let best = maximize_local(p.max(1e-6), 1e-6, 0.99, tol, max_iter, score);
            self.pinv = Some(if score(0.) >= score(best) { 0. } else { best });
        }
    }
}

// Each pattern and rate category needs its own scaling factor until
// probabilities have been mixed. Aggregate log scales would bias +G.
#[derive(Clone)]
struct Profile {
    values: Vec<[f64; 4]>,
    scale: Vec<f64>,
}
type Cache = Vec<Option<Arc<Profile>>>;

struct DnaAdj {
    // For each node u: (neighbor, edge_idx, child_slot) where child_slot is the
    // directed cache slot for (neighbor -> parent u), and child_slot ^ 1 is (u -> neighbor).
    entries: Vec<[(usize, usize, usize); 3]>,
    len: Vec<u8>,
}

impl DnaAdj {
    fn build(tree: &Tree) -> Self {
        let nodes = (2 * tree.n).saturating_sub(2).max(tree.n);
        let mut entries = vec![[(0usize, 0usize, 0usize); 3]; nodes];
        let mut len = vec![0u8; nodes];
        for (i, e) in tree.edges.iter().enumerate() {
            let [a, b] = e.ends;
            let slot_a = 2 * i;
            let slot_b = 2 * i + 1;
            let la = len[a] as usize;
            entries[a][la] = (b, i, slot_b);
            len[a] += 1;
            let lb = len[b] as usize;
            entries[b][lb] = (a, i, slot_a);
            len[b] += 1;
        }
        Self { entries, len }
    }

    #[inline]
    fn neighbors(&self, u: usize) -> &[(usize, usize, usize)] {
        &self.entries[u][..self.len[u] as usize]
    }
}

#[inline]
fn leaf_vec_raw(mask: u32) -> [f64; 4] {
    [
        f64::from(mask & 1 != 0),
        f64::from(mask & 2 != 0),
        f64::from(mask & 4 != 0),
        f64::from(mask & 8 != 0),
    ]
}

#[inline]
fn dot4(a: &[f64; 4], b: &[f64; 4]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}

#[inline]
fn leaf_lut_raw(mat: &Matrix) -> [[f64; 4]; 16] {
    let s = mat.as_slice();
    let c0 = [s[0], s[1], s[2], s[3]];
    let c1 = [s[4], s[5], s[6], s[7]];
    let c2 = [s[8], s[9], s[10], s[11]];
    let c3 = [s[12], s[13], s[14], s[15]];
    std::array::from_fn(|mask| {
        let mut v = [0.0; 4];
        if mask & 1 != 0 {
            for i in 0..4 {
                v[i] += c0[i];
            }
        }
        if mask & 2 != 0 {
            for i in 0..4 {
                v[i] += c1[i];
            }
        }
        if mask & 4 != 0 {
            for i in 0..4 {
                v[i] += c2[i];
            }
        }
        if mask & 8 != 0 {
            for i in 0..4 {
                v[i] += c3[i];
            }
        }
        v
    })
}

#[inline]
fn mat_as_array(mat: &Matrix) -> &[f64; 16] {
    mat.as_slice().try_into().unwrap()
}

#[inline]
fn vec_as_array(v: &Vector) -> [f64; 4] {
    [v[0], v[1], v[2], v[3]]
}

fn dfs_edge_order(adj: &DnaAdj, n: usize, n_edges: usize) -> Vec<usize> {
    if n < 3 {
        return (0..n_edges).collect();
    }
    let mut order = Vec::with_capacity(n_edges);
    fn walk(u: usize, parent: usize, n: usize, adj: &DnaAdj, order: &mut Vec<usize>) {
        for &(v, e, _) in adj.neighbors(u) {
            if v != parent {
                order.push(e);
                if v >= n {
                    walk(v, u, n, adj, order);
                }
            }
        }
    }
    walk(n, usize::MAX, n, adj, &mut order);
    order
}

enum ClassEdgeTerms {
    Inv {
        probs: Vec<f64>,
        scales: Vec<f64>,
    },
    Var {
        rate: f64,
        coeff: Vec<[f64; 4]>,
        scales: Vec<f64>,
    },
}

struct Class {
    cache: Option<Cache>,
    accelerated: bool,
    rate: f64,
    log_weight: f64,
    matrices: Vec<Matrix>,
}
struct EdgeTerms {
    rate: f64,
    left: Vec<Vector>,
    right: Vec<Vector>,
    weights: Vec<f64>,
}

// Four independent patterns per vector, with no horizontal reduction.
// Keep multiplication and summation order identical in the scalar tail.
fn accumulate(term: &EdgeTerms, mat: &Matrix, probs: &mut [f64], accelerated: bool) {
    use wide::f64x4;
    let end = if accelerated { probs.len() / 4 * 4 } else { 0 };
    for k in (0..end).step_by(4) {
        let lanes = |values: &[Vector], i: usize| {
            f64x4::from([
                values[k][i],
                values[k + 1][i],
                values[k + 2][i],
                values[k + 3][i],
            ])
        };
        let right: [_; 4] = std::array::from_fn(|j| lanes(&term.right, j));
        let mut total = f64x4::splat(0.);
        for i in 0..4 {
            let mut row = f64x4::splat(0.);
            for j in 0..4 {
                row += right[j] * f64x4::splat(mat[(i, j)]);
            }
            total += lanes(&term.left, i) * row;
        }
        for (i, p) in total.to_array().into_iter().enumerate() {
            probs[k + i] += term.weights[k + i] * p;
        }
    }
    for (j, p) in probs.iter_mut().enumerate().skip(end) {
        let mut total = 0.;
        for r in 0..4 {
            let mut row = 0.;
            for c in 0..4 {
                row += mat[(r, c)] * term.right[j][c];
            }
            total += term.left[j][r] * row;
        }
        *p += term.weights[j] * total;
    }
}

impl Tree {
    fn matrices(&self, m: &Model) -> Vec<Class> {
        m.classes()
            .into_iter()
            .map(|(rate, w)| Class {
                cache: None,
                accelerated: !cfg!(feature = "reference"),
                rate,
                log_weight: w.ln(),
                matrices: self
                    .edges
                    .iter()
                    .map(|e| m.transition(e.length * rate))
                    .collect(),
            })
            .collect()
    }
    #[allow(clippy::too_many_arguments)]
    fn profile_adj(
        &self,
        u: usize,
        parent: usize,
        slot: Option<usize>,
        adj: &DnaAdj,
        flat: &FlatDna,
        p: &[Matrix],
        cache: &mut Option<Cache>,
    ) -> Arc<Profile> {
        if let Some(s) = slot {
            if let Some(hit) = cache.as_ref().and_then(|c| c[s].as_ref()) {
                return Arc::clone(hit);
            }
        }
        let n_sites = flat.n_sites;
        if u < self.n {
            let values = flat
                .row(u)
                .iter()
                .map(|&mask| leaf_vec_raw(u32::from(mask)))
                .collect();
            return Arc::new(Profile {
                values,
                scale: vec![0.; n_sites],
            });
        }
        let mut kids = [(0usize, 0usize, 0usize); 3];
        let mut count = 0usize;
        for &(v, e, s) in adj.neighbors(u) {
            if v != parent {
                kids[count] = (v, e, s);
                count += 1;
            }
        }
        let result = if count == 2 {
            let [(v1, e1, s1), (v2, e2, s2)] = [kids[0], kids[1]];
            let mut values = vec![[0.0; 4]; n_sites];
            let mut scale = vec![0.0; n_sites];
            if v1 < self.n && v2 < self.n {
                let lut1 = leaf_lut_raw(&p[e1]);
                let lut2 = leaf_lut_raw(&p[e2]);
                crate::simd::dna_combine_leaf_leaf(
                    &lut1,
                    &lut2,
                    flat.row(v1),
                    flat.row(v2),
                    &mut values,
                    &mut scale,
                );
            } else if v1 < self.n || v2 < self.n {
                let (vl, el, vi, ei, si) = if v1 < self.n {
                    (v1, e1, v2, e2, s2)
                } else {
                    (v2, e2, v1, e1, s1)
                };
                let child = self.profile_adj(vi, u, Some(si), adj, flat, p, cache);
                let lut = leaf_lut_raw(&p[el]);
                crate::simd::dna_combine_leaf_node(
                    &lut,
                    mat_as_array(&p[ei]),
                    flat.row(vl),
                    &child.values,
                    &child.scale,
                    &mut values,
                    &mut scale,
                );
            } else {
                let c1 = self.profile_adj(v1, u, Some(s1), adj, flat, p, cache);
                let c2 = self.profile_adj(v2, u, Some(s2), adj, flat, p, cache);
                crate::simd::dna_combine_node_node(
                    mat_as_array(&p[e1]),
                    mat_as_array(&p[e2]),
                    &c1.values,
                    &c1.scale,
                    &c2.values,
                    &c2.scale,
                    &mut values,
                    &mut scale,
                );
            }
            Arc::new(Profile { values, scale })
        } else {
            let mut values = vec![[1.0; 4]; n_sites];
            let mut scale = vec![0.0; n_sites];
            let mut tmp = Vec::new();
            for &(v, e, s) in &kids[..count] {
                if v < self.n {
                    let lut = leaf_lut_raw(&p[e]);
                    let rv = flat.row(v);
                    for (x, &mv) in values.iter_mut().zip(rv) {
                        let l = lut[mv as usize];
                        for i in 0..4 {
                            x[i] *= l[i];
                        }
                    }
                } else {
                    let child = self.profile_adj(v, u, Some(s), adj, flat, p, cache);
                    tmp.resize(n_sites, [0.0; 4]);
                    crate::simd::dna_mat_mul_4(mat_as_array(&p[e]), &child.values, &mut tmp);
                    for j in 0..n_sites {
                        let t = tmp[j];
                        for i in 0..4 {
                            values[j][i] *= t[i];
                        }
                        scale[j] += child.scale[j];
                    }
                }
            }
            for (x, s) in values.iter_mut().zip(&mut scale) {
                let mut mx = x[0].max(x[1]).max(x[2].max(x[3]));
                if mx > 0.0 && mx < crate::simd::SCALE_THRESHOLD {
                    while mx < crate::simd::SCALE_THRESHOLD {
                        for v in x.iter_mut() {
                            *v *= crate::simd::SCALE_UP;
                        }
                        mx *= crate::simd::SCALE_UP;
                        *s -= crate::simd::LOG_SCALE_UP;
                    }
                }
            }
            Arc::new(Profile { values, scale })
        };
        if let Some(s) = slot {
            if let Some(c) = cache {
                c[s] = Some(Arc::clone(&result));
            }
        }
        result
    }
    // A changed edge affects exactly those directed messages whose
    // dependency subtree contains it. Messages pointing back remain valid.
    fn invalidate_adj(
        node: usize,
        parent: usize,
        adj: &DnaAdj,
        cache: &mut [Option<Arc<Profile>>],
    ) {
        for &(next, _, child_slot) in adj.neighbors(node) {
            if next != parent {
                let slot = child_slot ^ 1;
                if cache[slot].take().is_some() {
                    Self::invalidate_adj(next, node, adj, cache);
                }
            }
        }
    }
    #[cfg(test)]
    pub fn score(&self, d: &Patterns, m: &Model, root: usize) -> f64 {
        let flat = FlatDna::from_patterns(d);
        self.score_flat(&flat, m, root)
    }
    /// Zero-allocation recursive postorder evaluation writing node `(u -> parent)` into `stack[slot]`.
    #[allow(clippy::too_many_arguments)]
    fn fill_score_node(
        &self,
        u: usize,
        parent: usize,
        slot: usize,
        adj: &DnaAdj,
        flat: &FlatDna,
        p: &[Matrix],
        stack: &mut Vec<ScoreBuf>,
    ) {
        let n_sites = flat.n_sites;
        if stack.len() <= slot {
            stack.resize_with(slot + 1, || (Vec::new(), Vec::new()));
        }
        if u < self.n {
            let (vals, sc) = &mut stack[slot];
            vals.resize(n_sites, [0.0; 4]);
            sc.resize(n_sites, 0.0);
            for (dst, &mask) in vals.iter_mut().zip(flat.row(u)) {
                *dst = leaf_vec_raw(u32::from(mask));
            }
            sc.fill(0.0);
            return;
        }
        let mut kids = [(0usize, 0usize); 3];
        let mut count = 0usize;
        for &(v, e, _) in adj.neighbors(u) {
            if v != parent {
                kids[count] = (v, e);
                count += 1;
            }
        }
        if count == 2 {
            let [(v1, e1), (v2, e2)] = [kids[0], kids[1]];
            if v1 < self.n && v2 < self.n {
                let (vals, sc) = &mut stack[slot];
                vals.resize(n_sites, [0.0; 4]);
                sc.resize(n_sites, 0.0);
                let lut1 = leaf_lut_raw(&p[e1]);
                let lut2 = leaf_lut_raw(&p[e2]);
                crate::simd::dna_combine_leaf_leaf(
                    &lut1,
                    &lut2,
                    flat.row(v1),
                    flat.row(v2),
                    vals,
                    sc,
                );
            } else if v1 < self.n || v2 < self.n {
                let (vl, el, vi, ei) = if v1 < self.n {
                    (v1, e1, v2, e2)
                } else {
                    (v2, e2, v1, e1)
                };
                self.fill_score_node(vi, u, slot + 1, adj, flat, p, stack);
                let (left_part, right_part) = stack.split_at_mut(slot + 1);
                let (vals, sc) = &mut left_part[slot];
                let (c_vals, c_sc) = &right_part[0];
                vals.resize(n_sites, [0.0; 4]);
                sc.resize(n_sites, 0.0);
                let lut = leaf_lut_raw(&p[el]);
                crate::simd::dna_combine_leaf_node(
                    &lut,
                    mat_as_array(&p[ei]),
                    flat.row(vl),
                    c_vals,
                    c_sc,
                    vals,
                    sc,
                );
            } else {
                self.fill_score_node(v1, u, slot + 1, adj, flat, p, stack);
                self.fill_score_node(v2, u, slot + 2, adj, flat, p, stack);
                let (left_part, right_part) = stack.split_at_mut(slot + 1);
                let (vals, sc) = &mut left_part[slot];
                let (c1_vals, c1_sc) = &right_part[0];
                let (c2_vals, c2_sc) = &right_part[1];
                vals.resize(n_sites, [0.0; 4]);
                sc.resize(n_sites, 0.0);
                crate::simd::dna_combine_node_node(
                    mat_as_array(&p[e1]),
                    mat_as_array(&p[e2]),
                    c1_vals,
                    c1_sc,
                    c2_vals,
                    c2_sc,
                    vals,
                    sc,
                );
            }
            return;
        }
        // Root node (3 children): combine first two children into `slot`, then multiply third.
        if stack.len() <= slot + 2 {
            stack.resize_with(slot + 3, || (Vec::new(), Vec::new()));
        }
        let mut started = false;
        for &(v, e) in &kids[..count] {
            if !started {
                if v < self.n {
                    let (vals, sc) = &mut stack[slot];
                    vals.resize(n_sites, [0.0; 4]);
                    sc.resize(n_sites, 0.0);
                    let lut = leaf_lut_raw(&p[e]);
                    for (dst, &mv) in vals.iter_mut().zip(flat.row(v)) {
                        *dst = lut[mv as usize];
                    }
                    sc.fill(0.0);
                } else {
                    self.fill_score_node(v, u, slot + 1, adj, flat, p, stack);
                    let (left_part, right_part) = stack.split_at_mut(slot + 1);
                    let (vals, sc) = &mut left_part[slot];
                    let (c_vals, c_sc) = &right_part[0];
                    vals.resize(n_sites, [0.0; 4]);
                    sc.resize(n_sites, 0.0);
                    crate::simd::dna_mat_mul_4(mat_as_array(&p[e]), c_vals, vals);
                    sc.copy_from_slice(c_sc);
                }
                started = true;
            } else if v < self.n {
                let (vals, _sc) = &mut stack[slot];
                let lut = leaf_lut_raw(&p[e]);
                for (dst, &mv) in vals.iter_mut().zip(flat.row(v)) {
                    let l = lut[mv as usize];
                    for i in 0..4 {
                        dst[i] *= l[i];
                    }
                }
            } else {
                self.fill_score_node(v, u, slot + 1, adj, flat, p, stack);
                if stack.len() <= slot + 2 {
                    stack.resize_with(slot + 3, || (Vec::new(), Vec::new()));
                }
                let (left_part, right_part) = stack.split_at_mut(slot + 1);
                let (vals, sc) = &mut left_part[slot];
                let (c_part, tmp_part) = right_part.split_at_mut(1);
                let (c_vals, c_sc) = &c_part[0];
                let (tmp, _) = &mut tmp_part[0];
                tmp.resize(n_sites, [0.0; 4]);
                crate::simd::dna_mat_mul_4(mat_as_array(&p[e]), c_vals, tmp);
                for j in 0..n_sites {
                    let t = tmp[j];
                    for i in 0..4 {
                        vals[j][i] *= t[i];
                    }
                    sc[j] += c_sc[j];
                }
            }
        }
        let (vals, sc) = &mut stack[slot];
        for (x, s) in vals.iter_mut().zip(sc.iter_mut()) {
            let mut mx = x[0].max(x[1]).max(x[2].max(x[3]));
            if mx > 0.0 && mx < crate::simd::SCALE_THRESHOLD {
                while mx < crate::simd::SCALE_THRESHOLD {
                    for val in x.iter_mut() {
                        *val *= crate::simd::SCALE_UP;
                    }
                    mx *= crate::simd::SCALE_UP;
                    *s -= crate::simd::LOG_SCALE_UP;
                }
            }
        }
    }

    fn score_flat(&self, flat: &FlatDna, m: &Model, root: usize) -> f64 {
        let adj = DnaAdj::build(self);
        let classes = self.matrices(m);
        let pi = vec_as_array(&m.pi);
        let compute = |c: &Class| -> (Vec<f64>, Vec<f64>, bool) {
            SCORE_STACK.with(|cell| {
                let mut stack = cell.borrow_mut();
                self.fill_score_node(root, usize::MAX, 0, &adj, flat, &c.matrices, &mut stack);
                let (vals, sc) = &stack[0];
                let w = c.log_weight.exp();
                let mut probs = Vec::with_capacity(flat.n_sites);
                let mut any_scaled = false;
                for (v, &s) in vals.iter().zip(sc.iter()) {
                    probs.push(w * dot4(&pi, v));
                    if s != 0.0 {
                        any_scaled = true;
                    }
                }
                let scales = if any_scaled { sc.clone() } else { Vec::new() };
                (probs, scales, any_scaled)
            })
        };
        let per_class: Vec<(Vec<f64>, Vec<f64>, bool)> =
            if classes.len() > 1 && flat.n_sites >= 128 && rayon::current_num_threads() > 1 {
                classes.par_iter().map(compute).collect()
            } else {
                classes.iter().map(compute).collect()
            };
        let all_unscaled = per_class.iter().all(|c| !c.2);
        let mut total = 0.;
        if all_unscaled {
            for (j, &w) in flat.weights.iter().enumerate() {
                let mut sum = 0.0;
                for c in &per_class {
                    sum += c.0[j];
                }
                total += w * sum.ln();
            }
        } else {
            for (j, &w) in flat.weights.iter().enumerate() {
                let mut mx = f64::NEG_INFINITY;
                for c in &per_class {
                    if c.0[j] > 0.0 {
                        let s = if c.2 { c.1[j] } else { 0.0 };
                        mx = mx.max(s);
                    }
                }
                if !mx.is_finite() {
                    return f64::NEG_INFINITY;
                }
                let mut sum = 0.0;
                for c in &per_class {
                    if c.0[j] > 0.0 {
                        let s = if c.2 { c.1[j] } else { 0.0 };
                        sum += c.0[j] * (s - mx).exp();
                    }
                }
                total += w * (mx + sum.ln());
            }
        }
        total
    }
    fn optimize_edge_adj(
        &mut self,
        flat: &FlatDna,
        m: &Model,
        p: &mut [Class],
        i: usize,
        adj: &DnaAdj,
        parallel_classes: bool,
    ) -> f64 {
        let [a, b] = self.edges[i].ends;
        let slot_a = 2 * i;
        let slot_b = 2 * i + 1;
        let n_sites = flat.n_sites;
        let accelerated = p[0].accelerated && !cfg!(feature = "reference");
        let mut max_scale = vec![f64::NEG_INFINITY; n_sites];
        if accelerated {
            let rev_lut = leaf_lut_raw(&m.right_ev);
            let rev_arr = mat_as_array(&m.right_ev);
            let pi_arr = vec_as_array(&m.pi);
            let pi_lut: [[f64; 4]; 16] = std::array::from_fn(|mask| {
                let lv = leaf_vec_raw(mask as u32);
                [
                    pi_arr[0] * lv[0],
                    pi_arr[1] * lv[1],
                    pi_arr[2] * lv[2],
                    pi_arr[3] * lv[3],
                ]
            });
            let build_class = |c: &mut Class| -> ClassEdgeTerms {
                if c.rate == 0. {
                    let mut probs = vec![0.; n_sites];
                    let mut scales = vec![f64::NEG_INFINITY; n_sites];
                    if a < self.n && b >= self.n {
                        let right = self.profile_adj(
                            b,
                            a,
                            Some(slot_b),
                            adj,
                            flat,
                            &c.matrices,
                            &mut c.cache,
                        );
                        let ra = flat.row(a);
                        for j in 0..n_sites {
                            let prob = dot4(&pi_lut[ra[j] as usize], &right.values[j]);
                            if prob > 0. {
                                probs[j] = prob;
                                scales[j] = right.scale[j] + c.log_weight;
                            }
                        }
                    } else if b < self.n && a >= self.n {
                        let left = self.profile_adj(
                            a,
                            b,
                            Some(slot_a),
                            adj,
                            flat,
                            &c.matrices,
                            &mut c.cache,
                        );
                        let rb = flat.row(b);
                        for j in 0..n_sites {
                            let prob = dot4(&pi_lut[rb[j] as usize], &left.values[j]);
                            if prob > 0. {
                                probs[j] = prob;
                                scales[j] = left.scale[j] + c.log_weight;
                            }
                        }
                    } else if a < self.n && b < self.n {
                        let ra = flat.row(a);
                        let rb = flat.row(b);
                        for j in 0..n_sites {
                            let prob =
                                dot4(&pi_lut[ra[j] as usize], &leaf_vec_raw(u32::from(rb[j])));
                            if prob > 0. {
                                probs[j] = prob;
                                scales[j] = c.log_weight;
                            }
                        }
                    } else {
                        let left = self.profile_adj(
                            a,
                            b,
                            Some(slot_a),
                            adj,
                            flat,
                            &c.matrices,
                            &mut c.cache,
                        );
                        let right = self.profile_adj(
                            b,
                            a,
                            Some(slot_b),
                            adj,
                            flat,
                            &c.matrices,
                            &mut c.cache,
                        );
                        for j in 0..n_sites {
                            let l = left.values[j];
                            let r = right.values[j];
                            let prob = pi_arr[0] * l[0] * r[0]
                                + pi_arr[1] * l[1] * r[1]
                                + pi_arr[2] * l[2] * r[2]
                                + pi_arr[3] * l[3] * r[3];
                            if prob > 0. {
                                probs[j] = prob;
                                scales[j] = left.scale[j] + right.scale[j] + c.log_weight;
                            }
                        }
                    }
                    ClassEdgeTerms::Inv { probs, scales }
                } else {
                    let mut coeff = vec![[0.0; 4]; n_sites];
                    let mut scales = Vec::with_capacity(n_sites);
                    if a < self.n && b >= self.n {
                        let right = self.profile_adj(
                            b,
                            a,
                            Some(slot_b),
                            adj,
                            flat,
                            &c.matrices,
                            &mut c.cache,
                        );
                        crate::simd::dna_mat_mul_4(rev_arr, &right.values, &mut coeff);
                        let ra = flat.row(a);
                        for j in 0..n_sites {
                            scales.push(right.scale[j] + c.log_weight);
                            let la = rev_lut[ra[j] as usize];
                            for k in 0..4 {
                                coeff[j][k] *= la[k];
                            }
                        }
                    } else if b < self.n && a >= self.n {
                        let left = self.profile_adj(
                            a,
                            b,
                            Some(slot_a),
                            adj,
                            flat,
                            &c.matrices,
                            &mut c.cache,
                        );
                        crate::simd::dna_mat_mul_4(rev_arr, &left.values, &mut coeff);
                        let rb = flat.row(b);
                        for j in 0..n_sites {
                            scales.push(left.scale[j] + c.log_weight);
                            let lb = rev_lut[rb[j] as usize];
                            for k in 0..4 {
                                coeff[j][k] *= lb[k];
                            }
                        }
                    } else if a < self.n && b < self.n {
                        let ra = flat.row(a);
                        let rb = flat.row(b);
                        for j in 0..n_sites {
                            scales.push(c.log_weight);
                            let la = rev_lut[ra[j] as usize];
                            let lb = rev_lut[rb[j] as usize];
                            coeff[j] = [la[0] * lb[0], la[1] * lb[1], la[2] * lb[2], la[3] * lb[3]];
                        }
                    } else {
                        let left = self.profile_adj(
                            a,
                            b,
                            Some(slot_a),
                            adj,
                            flat,
                            &c.matrices,
                            &mut c.cache,
                        );
                        let right = self.profile_adj(
                            b,
                            a,
                            Some(slot_b),
                            adj,
                            flat,
                            &c.matrices,
                            &mut c.cache,
                        );
                        EDGE_TMP.with(|cell| {
                            let mut tmp = cell.borrow_mut();
                            tmp.resize(n_sites, [0.0; 4]);
                            crate::simd::dna_mat_mul_4(rev_arr, &left.values, &mut coeff);
                            crate::simd::dna_mat_mul_4(rev_arr, &right.values, &mut tmp);
                            for j in 0..n_sites {
                                scales.push(left.scale[j] + right.scale[j] + c.log_weight);
                                let t = tmp[j];
                                for k in 0..4 {
                                    coeff[j][k] *= t[k];
                                }
                            }
                        });
                    }
                    ClassEdgeTerms::Var {
                        rate: c.rate,
                        coeff,
                        scales,
                    }
                }
            };
            let built: Vec<ClassEdgeTerms> = if parallel_classes
                && p.len() > 1
                && n_sites >= 512
                && rayon::current_num_threads() > 1
            {
                p.par_iter_mut().map(build_class).collect()
            } else {
                p.iter_mut().map(build_class).collect()
            };
            let mut var_classes: Vec<(f64, Vec<[f64; 4]>, Vec<f64>)> = Vec::with_capacity(p.len());
            let mut inv_probs = vec![0.; n_sites];
            let mut inv_scales = vec![f64::NEG_INFINITY; n_sites];
            for item in built {
                match item {
                    ClassEdgeTerms::Inv { probs, scales } => {
                        for j in 0..n_sites {
                            if scales[j].is_finite() {
                                inv_probs[j] = probs[j];
                                inv_scales[j] = scales[j];
                                max_scale[j] = max_scale[j].max(scales[j]);
                            }
                        }
                    }
                    ClassEdgeTerms::Var {
                        rate,
                        coeff,
                        scales,
                    } => {
                        for (mx, &s) in max_scale.iter_mut().zip(&scales) {
                            *mx = mx.max(s);
                        }
                        var_classes.push((rate, coeff, scales));
                    }
                }
            }
            for j in 0..n_sites {
                if inv_scales[j].is_finite() {
                    inv_probs[j] *= (inv_scales[j] - max_scale[j]).exp();
                }
            }
            for (_, _, scales) in &mut var_classes {
                for (s, &mx) in scales.iter_mut().zip(&max_scale) {
                    *s = (*s - mx).exp();
                }
            }
            let lam = vec_as_array(&m.lambda);
            let evaluate = |length: f64| {
                DNA_SCRATCH.with(|cell| {
                    let mut scratch = cell.borrow_mut();
                    let probs = &mut scratch.0;
                    probs.clear();
                    probs.extend_from_slice(&inv_probs);
                    for (rate, coeff, weights) in &var_classes {
                        let exp = [
                            (lam[0] * length * *rate).exp(),
                            (lam[1] * length * *rate).exp(),
                            (lam[2] * length * *rate).exp(),
                            (lam[3] * length * *rate).exp(),
                        ];
                        crate::simd::dna_edge_eval(coeff, &exp, weights, probs);
                    }
                    probs
                        .iter()
                        .zip(&flat.weights)
                        .map(|(prob, &w)| w * prob.ln())
                        .sum::<f64>()
                })
            };
            let derivs = |length: f64| -> Option<[f64; 3]> {
                DNA_SCRATCH.with(|cell| {
                    let mut scratch = cell.borrow_mut();
                    let (probs, g_vec, h_vec) = &mut *scratch;
                    probs.clear();
                    probs.extend_from_slice(&inv_probs);
                    g_vec.resize(n_sites, 0.);
                    g_vec[..n_sites].fill(0.);
                    h_vec.resize(n_sites, 0.);
                    h_vec[..n_sites].fill(0.);
                    for (rate, coeff, weights) in &var_classes {
                        let lr = length * *rate;
                        let f0 = [
                            (lam[0] * lr).exp(),
                            (lam[1] * lr).exp(),
                            (lam[2] * lr).exp(),
                            (lam[3] * lr).exp(),
                        ];
                        let f1 = [
                            f0[0] * lam[0] * *rate,
                            f0[1] * lam[1] * *rate,
                            f0[2] * lam[2] * *rate,
                            f0[3] * lam[3] * *rate,
                        ];
                        let f2 = [
                            f1[0] * lam[0] * *rate,
                            f1[1] * lam[1] * *rate,
                            f1[2] * lam[2] * *rate,
                            f1[3] * lam[3] * *rate,
                        ];
                        if !crate::simd::dna_edge_derivs(
                            coeff,
                            &f0,
                            &f1,
                            &f2,
                            weights,
                            &mut probs[..n_sites],
                            &mut g_vec[..n_sites],
                            &mut h_vec[..n_sites],
                        ) {
                            return None;
                        }
                    }
                    let mut out = [0.; 3];
                    for (j, &weight) in flat.weights.iter().enumerate() {
                        let inv_p = 1.0 / probs[j];
                        let g = g_vec[j] * inv_p;
                        out[0] += weight * probs[j].ln();
                        out[1] += weight * g;
                        out[2] += weight * (h_vec[j] * inv_p - g * g);
                    }
                    out.iter().all(|v| v.is_finite()).then_some(out)
                })
            };
            let (length, raw_score) = match newton_1d(self.edges[i].length, derivs) {
                Ok(best) => best,
                Err(start) => {
                    let x = maximize(start, 1e-7, 10., evaluate);
                    (x, evaluate(x))
                }
            };
            self.edges[i].length = length;
            for c in p {
                if let Some(cache) = &mut c.cache {
                    Self::invalidate_adj(a, b, adj, cache);
                    Self::invalidate_adj(b, a, adj, cache);
                }
                c.matrices[i] = m.transition(length * c.rate);
            }
            return raw_score
                + max_scale
                    .iter()
                    .zip(&flat.weights)
                    .map(|(s, &w)| s * w)
                    .sum::<f64>();
        }
        let mut terms: Vec<_> = p
            .iter_mut()
            .map(|c| {
                let left_arc =
                    self.profile_adj(a, b, Some(slot_a), adj, flat, &c.matrices, &mut c.cache);
                let right =
                    self.profile_adj(b, a, Some(slot_b), adj, flat, &c.matrices, &mut c.cache);
                let mut left_vals: Vec<Vector> = left_arc
                    .values
                    .iter()
                    .map(|v| Vector::new(v[0], v[1], v[2], v[3]))
                    .collect();
                let right_vals: Vec<Vector> = right
                    .values
                    .iter()
                    .map(|v| Vector::new(v[0], v[1], v[2], v[3]))
                    .collect();
                let mut left_scale = left_arc.scale.clone();
                for (j, x) in left_vals.iter_mut().enumerate() {
                    x.component_mul_assign(&m.pi);
                    left_scale[j] += right.scale[j] + c.log_weight;
                    // An impossible invariant pattern must not set the scaling reference.
                    if c.rate == 0. && x.dot(&right_vals[j]) == 0. {
                        left_scale[j] = f64::NEG_INFINITY
                    }
                    max_scale[j] = max_scale[j].max(left_scale[j]);
                }
                EdgeTerms {
                    rate: c.rate,
                    left: left_vals,
                    right: right_vals,
                    weights: left_scale,
                }
            })
            .collect();
        for term in &mut terms {
            for (s, mx) in term.weights.iter_mut().zip(&max_scale) {
                *s = (*s - mx).exp();
            }
        }
        let evaluate = |length| {
            let mut probs = vec![0.; n_sites];
            for term in &terms {
                let mat = m.transition(length * term.rate);
                accumulate(term, &mat, &mut probs, false);
            }
            probs
                .iter()
                .zip(&flat.weights)
                .map(|(prob, &w)| w * prob.ln())
                .sum::<f64>()
        };
        let length = maximize(self.edges[i].length, 1e-7, 10., evaluate);
        self.edges[i].length = length;
        for c in p {
            if let Some(cache) = &mut c.cache {
                Self::invalidate_adj(a, b, adj, cache);
                Self::invalidate_adj(b, a, adj, cache);
            }
            c.matrices[i] = m.transition(length * c.rate);
        }
        evaluate(length)
            + max_scale
                .iter()
                .zip(&flat.weights)
                .map(|(s, &w)| s * w)
                .sum::<f64>()
    }
    fn sweep_flat(&mut self, flat: &FlatDna, m: &Model) {
        self.sweep_mode_flat(flat, m, !cfg!(feature = "reference"))
    }
    #[cfg(test)]
    pub(crate) fn sweep_mode(&mut self, d: &Patterns, m: &Model, accelerated: bool) {
        let flat = FlatDna::from_patterns(d);
        self.sweep_mode_flat(&flat, m, accelerated);
    }
    fn sweep_mode_flat(&mut self, flat: &FlatDna, m: &Model, accelerated: bool) {
        let adj = DnaAdj::build(self);
        let order = dfs_edge_order(&adj, self.n, self.edges.len());
        let mut p = self.matrices(m);
        self.configure_cache(flat.n_sites, &mut p, accelerated);
        for i in order {
            self.optimize_edge_adj(flat, m, &mut p, i, &adj, true);
        }
    }
    fn configure_cache(&self, n_sites: usize, p: &mut [Class], accelerated: bool) {
        // Only internal endpoints (u >= self.n) allocate a Profile: 3*n - 6 slots per class.
        // Shared read-only across candidate moves via Arc<Profile>, so divide budget by active
        // concurrent searches/models rather than total thread count.
        let cached_slots = 3usize.saturating_mul(self.n.saturating_sub(2)).max(1) * p.len();
        let bytes = n_sites.saturating_mul(40).saturating_mul(cached_slots);
        let budget_mib = std::env::var("PHYRUST_CACHE_MIB")
            .ok()
            .and_then(|v| v.parse::<usize>().ok())
            .unwrap_or(512);
        let active = DNA_CACHE_CONCURRENCY.load(Ordering::Relaxed).max(1);
        let limit = budget_mib.saturating_mul(1024 * 1024) / active;
        for class in p {
            class.accelerated = accelerated;
            if accelerated && bytes < limit {
                class.cache = Some(vec![None; self.edges.len() * 2]);
            }
        }
    }
}

fn newton_1d(start: f64, mut eval: impl FnMut(f64) -> Option<[f64; 3]>) -> Result<(f64, f64), f64> {
    let (mut lo, mut hi) = (1e-7, 10.);
    let mut x = start.clamp(lo, hi);
    let mut best = (x, f64::NEG_INFINITY);
    for _ in 0..10 {
        let [score, g, h] = eval(x).ok_or(best.0)?;
        if score < best.1 {
            return Err(best.0);
        }
        best = (x, score);
        if (x == lo && g < 0.) || (x == hi && g > 0.) {
            return Ok(best);
        }
        if h >= -1e-14 {
            return Err(x);
        }
        if g > 0. {
            lo = x;
        } else {
            hi = x;
        }
        let delta = -g / h;
        if delta.abs() < 1e-9 * (1. + x) {
            return Ok(best);
        }
        let next = x + delta;
        x = if next <= lo && lo > 1e-7 || next >= hi && hi < 10. {
            (lo + hi) * 0.5
        } else {
            next.clamp(lo, hi)
        };
    }
    Err(best.0)
}

// Local-bracketed Brent maximization on log coordinates.
// Probes around `x` and expands geometrically on the uphill side to isolate a
// tight bracket before invoking Brent, cutting evaluations 3-4x for model parameters.
pub(crate) fn maximize_local(
    x: f64,
    min: f64,
    max: f64,
    tol: f64,
    max_iter: usize,
    mut f: impl FnMut(f64) -> f64,
) -> f64 {
    let lo = min.ln();
    let hi = max.ln();
    let x0 = x.clamp(min, max);
    let f0 = f(x0);
    let mut best = (x0, f0);
    let mut eval = |z: f64| -> f64 {
        let pos = z.exp().clamp(min, max);
        let v = f(pos);
        if v.is_finite() && (!best.1.is_finite() || v > best.1) {
            best = (pos, v);
        }
        if v.is_finite() {
            -v
        } else {
            f64::INFINITY
        }
    };
    let z0 = x0.ln();
    let fz0 = if f0.is_finite() { -f0 } else { f64::INFINITY };
    let mut step = (0.25_f64).min(0.25 * (hi - lo)).max(1e-4);
    let (mut a, mut b, mut z, mut fz);
    let (mut w, mut fw, mut v, mut fv);

    // Probe right then left around z0 to establish a tight unimodal bracket.
    let zr = (z0 + step).min(hi);
    let fr = if zr > z0 + 1e-9 {
        eval(zr)
    } else {
        f64::INFINITY
    };
    if fr < fz0 {
        let mut left = z0;
        let mut fl = fz0;
        z = zr;
        fz = fr;
        let mut right = hi;
        let mut fr_bound = f64::INFINITY;
        while z < hi - 1e-9 {
            step *= 2.0;
            let next = (z + step).min(hi);
            let fnx = eval(next);
            if fnx < fz {
                left = z;
                fl = fz;
                z = next;
                fz = fnx;
            } else {
                right = next;
                fr_bound = fnx;
                break;
            }
        }
        a = left;
        b = right;
        if fl <= fr_bound {
            w = left;
            fw = fl;
            v = right;
            fv = fr_bound;
        } else {
            w = right;
            fw = fr_bound;
            v = left;
            fv = fl;
        }
    } else {
        let zl = (z0 - step).max(lo);
        let fl = if zl < z0 - 1e-9 {
            eval(zl)
        } else {
            f64::INFINITY
        };
        if fl < fz0 {
            let mut right = z0;
            let mut fr_b = fz0;
            z = zl;
            fz = fl;
            let mut left = lo;
            let mut fl_bound = f64::INFINITY;
            while z > lo + 1e-9 {
                step *= 2.0;
                let next = (z - step).max(lo);
                let fnx = eval(next);
                if fnx < fz {
                    right = z;
                    fr_b = fz;
                    z = next;
                    fz = fnx;
                } else {
                    left = next;
                    fl_bound = fnx;
                    break;
                }
            }
            a = left;
            b = right;
            if fr_b <= fl_bound {
                w = right;
                fw = fr_b;
                v = left;
                fv = fl_bound;
            } else {
                w = left;
                fw = fl_bound;
                v = right;
                fv = fr_b;
            }
        } else {
            a = zl;
            b = zr;
            z = z0;
            fz = fz0;
            if fl <= fr {
                w = zl;
                fw = fl;
                v = zr;
                fv = fr;
            } else {
                w = zr;
                fw = fr;
                v = zl;
                fv = fl;
            }
        }
    }

    const GOLD: f64 = 0.3819660112501051;
    let mut d = if fw.is_finite() { z - w } else { 0.0 };
    let mut e = if fw.is_finite() && fv.is_finite() {
        b - a
    } else {
        0.0
    };
    for _ in 0..max_iter {
        let xm = 0.5 * (a + b);
        let tol1 = tol * z.abs() + tol;
        let tol2 = 2.0 * tol1;
        if (z - xm).abs() <= tol2 - 0.5 * (b - a) {
            break;
        }
        let mut use_golden = true;
        if e.abs() > tol1 && fw.is_finite() && fv.is_finite() {
            let r = (z - w) * (fz - fv);
            let mut q = (z - v) * (fz - fw);
            let mut p = (z - v) * q - (z - w) * r;
            q = 2.0 * (q - r);
            if q > 0.0 {
                p = -p;
            } else {
                q = -q;
            }
            let etemp = e;
            e = d;
            if p.abs() < (0.5 * q * etemp).abs() && p > q * (a - z) && p < q * (b - z) {
                d = p / q;
                let u = z + d;
                if u - a < tol2 || b - u < tol2 {
                    d = if z < xm { tol1 } else { -tol1 };
                }
                use_golden = false;
            }
        }
        if use_golden {
            e = if z < xm { b - z } else { a - z };
            d = GOLD * e;
        }
        let u = if d.abs() >= tol1 {
            z + d
        } else if d > 0.0 {
            z + tol1
        } else {
            z - tol1
        };
        let fu = eval(u);
        if fu <= fz {
            if u >= z {
                a = z;
            } else {
                b = z;
            }
            v = w;
            fv = fw;
            w = z;
            fw = fz;
            z = u;
            fz = fu;
        } else {
            if u < z {
                a = u;
            } else {
                b = u;
            }
            if fu <= fw || w == z {
                v = w;
                fv = fw;
                w = u;
                fw = fu;
            } else if fu <= fv || v == z || v == w {
                v = u;
                fv = fu;
            }
        }
    }
    best.0
}

// Brent's method on log coordinates with golden-section fallback,
// retaining the incumbent on ties.
pub(crate) fn maximize(x: f64, min: f64, max: f64, mut f: impl FnMut(f64) -> f64) -> f64 {
    let (mut a, mut b) = (min.ln(), max.ln());
    let f0 = f(x);
    let mut best = (x, f0);
    let mut eval = |z: f64| -> f64 {
        let pos = z.exp().clamp(min, max);
        let v = f(pos);
        if v.is_finite() && (!best.1.is_finite() || v > best.1) {
            best = (pos, v);
        }
        if v.is_finite() {
            -v
        } else {
            f64::INFINITY
        }
    };
    const GOLD: f64 = 0.3819660112501051;
    let z0 = x.clamp(min, max).ln();
    let span = b - a;
    let (mut z, mut fz) = if f0.is_finite() && z0 > a + 0.05 * span && z0 < b - 0.05 * span {
        (z0, -f0)
    } else {
        let mid = a + GOLD * span;
        (mid, eval(mid))
    };
    let (mut w, mut v) = (z, z);
    let (mut fw, mut fv) = (fz, fz);
    let (mut d, mut e) = (0.0_f64, 0.0_f64);
    for _ in 0..28 {
        let xm = 0.5 * (a + b);
        let tol1 = 1e-7 * z.abs() + 1e-7;
        let tol2 = 2.0 * tol1;
        if (z - xm).abs() <= tol2 - 0.5 * (b - a) {
            break;
        }
        let mut use_golden = true;
        if e.abs() > tol1 {
            let r = (z - w) * (fz - fv);
            let mut q = (z - v) * (fz - fw);
            let mut p = (z - v) * q - (z - w) * r;
            q = 2.0 * (q - r);
            if q > 0.0 {
                p = -p;
            } else {
                q = -q;
            }
            let etemp = e;
            e = d;
            if p.abs() < (0.5 * q * etemp).abs() && p > q * (a - z) && p < q * (b - z) {
                d = p / q;
                let u = z + d;
                if u - a < tol2 || b - u < tol2 {
                    d = if z < xm { tol1 } else { -tol1 };
                }
                use_golden = false;
            }
        }
        if use_golden {
            e = if z < xm { b - z } else { a - z };
            d = GOLD * e;
        }
        let u = if d.abs() >= tol1 {
            z + d
        } else if d > 0.0 {
            z + tol1
        } else {
            z - tol1
        };
        let fu = eval(u);
        if fu <= fz {
            if u >= z {
                a = z;
            } else {
                b = z;
            }
            v = w;
            fv = fw;
            w = z;
            fw = fz;
            z = u;
            fz = fu;
        } else {
            if u < z {
                a = u;
            } else {
                b = u;
            }
            if fu <= fw || w == z {
                v = w;
                fv = fw;
                w = u;
                fw = fu;
            } else if fu <= fv || v == z || v == w {
                v = u;
                fv = fu;
            }
        }
    }
    if (z - min.ln()).abs() < 0.05 {
        eval(min.ln());
    }
    if (max.ln() - z).abs() < 0.05 {
        eval(max.ln());
    }
    best.0
}

// A bounded pattern search along and across the alpha/invariant ridge.
// Each trial is based on the original tree, never on a rejected trial.
pub(crate) fn joint_rates(
    tree: &Tree,
    alpha: f64,
    pinv: f64,
    initial: f64,
    allow_scale: bool,
    mut evaluate: impl FnMut(&Tree, f64, f64) -> f64,
) -> (Tree, f64, f64, f64) {
    let mut best = (tree.clone(), alpha, pinv, initial);
    let mut step: f64 = 0.36;
    for _ in 0..10 {
        let (_, a, p, old) = best;
        for (da, dp) in [
            (1., 1.),
            (-1., -1.),
            (1., 0.),
            (-1., 0.),
            (0., 1.),
            (0., -1.),
            (1., -1.),
            (-1., 1.),
        ] {
            let x = (a * (da * step).exp()).clamp(0.1, 50.);
            let y = (p + dp * step * 0.28).clamp(0., 0.99);
            if x == a && y == p {
                continue;
            }
            let mut trial = tree.clone();
            for scaled in [false, true] {
                if scaled {
                    if !allow_scale || y == pinv {
                        break;
                    }
                    // The variable classes use rate r/(1-p).
                    for e in &mut trial.edges {
                        e.length = (e.length * (1. - y) / (1. - pinv)).clamp(1e-7, 10.);
                    }
                }
                let value = evaluate(&trial, x, y);
                if value.is_finite() && value > best.3 + 1e-8 {
                    best = (trial.clone(), x, y, value);
                }
            }
        }
        if best.3 == old {
            step *= 0.5;
        }
    }
    best
}

pub fn search(d: &Patterns, name: &str, count: usize, spr: bool) -> (Tree, Model, f64, Vec<f64>) {
    search_seeded(d, name, count, spr, 42)
}

pub fn search_seeded(
    d: &Patterns,
    name: &str,
    count: usize,
    spr: bool,
    seed: u64,
) -> (Tree, Model, f64, Vec<f64>) {
    let flat = FlatDna::from_patterns(d);
    let starts: Vec<(usize, Tree)> = d
        .start()
        .starts_seeded(count, seed)
        .into_iter()
        .enumerate()
        .collect();
    let runs: Vec<(Tree, Model, f64)> = if starts.len() > 1 && rayon::current_num_threads() > 1 {
        let _scope = DnaCacheScope::enter(starts.len().min(rayon::current_num_threads()));
        starts
            .into_par_iter()
            .map(|(i, start)| optimize(d, &flat, name, start, spr, seed.wrapping_add(i as u64)))
            .collect()
    } else {
        starts
            .into_iter()
            .map(|(i, start)| optimize(d, &flat, name, start, spr, seed.wrapping_add(i as u64)))
            .collect()
    };
    let mut scores = Vec::with_capacity(runs.len());
    let mut best = None;
    for run in runs {
        scores.push(run.2);
        if best
            .as_ref()
            .is_none_or(|b: &(Tree, Model, f64)| run.2 > b.2)
        {
            best = Some(run)
        }
    }
    let (mut tree, model, mut score) = best.unwrap();
    if spr && d.n >= 5 && d.n <= 96 {
        let winner = scores
            .iter()
            .position(|&s| s.to_bits() == score.to_bits())
            .unwrap();
        for _ in 0..4 {
            if !paired_step(&mut tree, &mut score, &model, &flat) {
                break;
            }
            // The local changes can shift optimal lengths outside the five subtrees.
            for _ in 0..4 {
                let previous = score;
                tree.sweep_flat(&flat, &model);
                score = tree.score_flat(&flat, &model, d.n);
                if score - previous < 1e-6 {
                    break;
                }
            }
        }
        scores[winner] = score;
    }
    if d.n >= 32 {
        let winner = scores
            .iter()
            .position(|&s| s.to_bits() == score.to_bits())
            .unwrap();
        for _ in 0..3 {
            let base = tree.messages(&flat, &model);
            let candidates: Vec<(usize, usize, Tree)> = (0..tree.edges.len())
                .flat_map(|e| {
                    tree.around(e)
                        .into_iter()
                        .enumerate()
                        .map(move |(i, (trial, _))| (e, i, trial))
                })
                .collect();
            let ranked: Vec<_> = candidates
                .into_par_iter()
                .map(|(e, i, mut trial)| {
                    let (mut matrices, adj) = trial.trial_matrices(&tree, &base, e, &model);
                    let value =
                        trial.optimize_edge_adj(&flat, &model, &mut matrices, e, &adj, false);
                    crate::tree::Nni::new(e, i, trial.edges[e].length, value)
                })
                .collect();
            drop(base);
            let Some(next) = tree.batch_nni(
                ranked,
                32,
                &mut score,
                |trial, e| trial.refit_local_flat(&flat, &model, e, true),
                |trial| trial.score_flat(&flat, &model, d.n),
            ) else {
                break;
            };
            tree = next;
            let mut trial = tree.clone();
            trial.sweep_flat(&flat, &model);
            let value = trial.score_flat(&flat, &model, d.n);
            if value.is_finite() && value > score {
                tree = trial;
                score = value;
            }
        }
        if spr && d.n >= 100 {
            let accepted = tree.adaptive_spr(
                &mut score,
                |current, moves| {
                    let base = current.messages(&flat, &model);
                    moves
                        .par_iter_mut()
                        .map(|(trial, e)| {
                            let (mut matrices, adj) =
                                trial.trial_matrices(current, &base, *e, &model);
                            trial.optimize_edge_adj(&flat, &model, &mut matrices, *e, &adj, false)
                        })
                        .collect()
                },
                |trial, e| {
                    trial.refit_local_flat(&flat, &model, e, true);
                },
                |trial| trial.score_flat(&flat, &model, d.n),
            );
            if accepted > 0 {
                let mut trial = tree.clone();
                trial.sweep_flat(&flat, &model);
                let value = trial.score_flat(&flat, &model, d.n);
                if value.is_finite() && value > score {
                    tree = trial;
                    score = value;
                }
            }
        }
        scores[winner] = score;
    }
    (tree, model, score, scores)
}
fn optimize(
    d: &Patterns,
    flat: &FlatDna,
    name: &str,
    mut tree: Tree,
    spr: bool,
    seed: u64,
) -> (Tree, Model, f64) {
    use rand::SeedableRng;
    let mut rng = rand::rngs::StdRng::seed_from_u64(seed);
    let mut model = Model::new(name, d);
    let mut score = tree.score_flat(flat, &model, d.n);
    let mut need_model_opt = true;
    let mut spr_clean = false;
    for pass in 0..12 {
        let previous = score;
        tree.sweep_flat(flat, &model);
        if need_model_opt || pass <= 1 {
            let model_gain = model.optimize_params(&tree, flat, d.n, pass == 0);
            need_model_opt = model_gain > 2e-2;
            if model_gain > 2.0 {
                spr_clean = false;
            }
        }
        score = tree.score_flat(flat, &model, d.n);
        let moved = improve(&mut tree, &mut score, &model, flat, None);
        if moved {
            spr_clean = false;
        }
        let mut spr_moved = false;
        // Avoid running redundant full-radius SPR sweeps on an unchanged topology
        // while initial coarse GTR/+FO rates are still shifting rapidly, or after
        // SPR has already exhausted the current topology and model.
        let run_spr = spr && !spr_clean && (!moved || pass == 11) && !(pass == 0 && need_model_opt);
        if run_spr {
            let mut radius = Radius::default();
            // Limit successful resets as well as unsuccessful expansions.
            for _ in 0..6 {
                let (lo, hi) = radius.band();
                let limit = if d.n < 32 {
                    256
                } else if d.n < 80 {
                    160
                } else {
                    96
                };
                let moves = tree.spr_band(lo, hi, limit, &mut rng);
                let better = improve(&mut tree, &mut score, &model, flat, Some(moves));
                spr_moved |= better;
                if !radius.advance(better) {
                    // Cross a likelihood valley on a private copy. Never lose the incumbent.
                    use rand::seq::SliceRandom;
                    let choice = tree.neighbors().choose(&mut rng).cloned();
                    if let Some((mut trial, edge)) = choice {
                        let mut local = trial.refit_local_flat(flat, &model, edge, true);
                        for _ in 0..2 {
                            if !improve(&mut trial, &mut local, &model, flat, None) {
                                break;
                            }
                        }
                        if local > score + 1e-8 {
                            tree = trial;
                            score = local;
                            spr_moved = true;
                        }
                    }
                    break;
                }
            }
            if !spr_moved {
                spr_clean = true;
            }
        }
        if moved || spr_moved {
            need_model_opt = true;
        }
        if !moved && !spr_moved && (!spr || spr_clean) && !need_model_opt && score - previous < 1e-5
        {
            break;
        }
        if !moved && !spr_moved && (!spr || spr_clean) && score - previous < 1e-6 {
            break;
        }
    }
    tree.sweep_flat(flat, &model);
    score = tree.score_flat(flat, &model, d.n);
    if let (Some(a), Some(p)) = (model.alpha, model.pinv) {
        let mut trial = model.clone();
        let (mut t, x, y, value) = joint_rates(&tree, a, p, score, true, |t, x, y| {
            trial.alpha = Some(x);
            trial.pinv = Some(y);
            t.score_flat(flat, &trial, d.n)
        });
        if value > score {
            trial.alpha = Some(x);
            trial.pinv = Some(y);
            t.sweep_flat(flat, &trial);
            let final_score = t.score_flat(flat, &trial, d.n);
            if final_score.is_finite() && final_score > score {
                return (t, trial, final_score);
            }
        }
    }
    (tree, model, score)
}

#[derive(Default)]
pub(crate) struct Radius(usize);
impl Radius {
    pub(crate) fn band(&self) -> (usize, usize) {
        [(2, 2), (3, 3), (4, 5)][self.0]
    }
    pub(crate) fn advance(&mut self, better: bool) -> bool {
        if better {
            self.0 = 0;
        } else if self.0 < 2 {
            self.0 += 1;
        } else {
            return false;
        }
        true
    }
}

impl Tree {
    #[cfg(test)]
    pub(crate) fn refit_local(&mut self, d: &Patterns, m: &Model, edge: usize) -> f64 {
        let flat = FlatDna::from_patterns(d);
        self.refit_local_flat(&flat, m, edge, true)
    }

    fn refit_local_flat(
        &mut self,
        flat: &FlatDna,
        m: &Model,
        edge: usize,
        parallel_classes: bool,
    ) -> f64 {
        let adj = DnaAdj::build(self);
        let [a, b] = self.edges[edge].ends;
        let mut nearby = [0usize; 4];
        let mut count = 0usize;
        for &(v, i, _) in adj.neighbors(a) {
            if v != b {
                nearby[count] = i;
                count += 1;
            }
        }
        for &(v, i, _) in adj.neighbors(b) {
            if v != a {
                nearby[count] = i;
                count += 1;
            }
        }
        let mut matrices = self.matrices(m);
        self.configure_cache(flat.n_sites, &mut matrices, !cfg!(feature = "reference"));
        for &i in &nearby[..count] {
            self.optimize_edge_adj(flat, m, &mut matrices, i, &adj, parallel_classes);
        }
        self.optimize_edge_adj(flat, m, &mut matrices, edge, &adj, parallel_classes)
    }
}

impl Tree {
    // All directed profiles of the incumbent, immutable throughout a round.
    fn messages(&self, flat: &FlatDna, m: &Model) -> Vec<Class> {
        let adj = DnaAdj::build(self);
        let mut p = self.matrices(m);
        self.configure_cache(flat.n_sites, &mut p, !cfg!(feature = "reference"));
        let fill = |c: &mut Class| {
            if c.cache.is_none() {
                return;
            }
            for (ei, e) in self.edges.iter().enumerate() {
                let [a, b] = e.ends;
                for (u, v, slot) in [(a, b, 2 * ei), (b, a, 2 * ei + 1)] {
                    if u >= self.n && c.cache.as_ref().unwrap()[slot].is_none() {
                        self.profile_adj(u, v, Some(slot), &adj, flat, &c.matrices, &mut c.cache);
                    }
                }
            }
        };
        if p.len() > 1 && flat.n_sites >= 128 && rayon::current_num_threads() > 1 {
            p.par_iter_mut().for_each(fill);
        } else {
            p.iter_mut().for_each(fill);
        }
        p
    }

    // Mark the paths from changed endpoints back to the scoring edge.
    // Outside those paths the directed subtrees and their lengths are identical.
    fn trial_matrices(
        &self,
        old: &Tree,
        base: &[Class],
        edge: usize,
        m: &Model,
    ) -> (Vec<Class>, DnaAdj) {
        let adj = DnaAdj::build(self);
        let mut dirty = vec![false; 2 * self.n - 2];
        let mut changed = vec![];
        for (i, (a, b)) in self.edges.iter().zip(&old.edges).enumerate() {
            if a.ends != b.ends || a.length != b.length {
                for x in a.ends.into_iter().chain(b.ends) {
                    dirty[x] = true;
                }
                changed.push(i);
            }
        }
        fn mark(u: usize, parent: usize, adj: &DnaAdj, dirty: &mut [bool]) {
            for &(v, _, _) in adj.neighbors(u) {
                if v != parent {
                    mark(v, u, adj, dirty);
                    dirty[u] |= dirty[v];
                }
            }
        }
        let [a, b] = self.edges[edge].ends;
        dirty[a] = true;
        dirty[b] = true;
        mark(a, b, &adj, &mut dirty);
        mark(b, a, &adj, &mut dirty);
        let classes = base
            .iter()
            .map(|c| {
                let mut matrices = c.matrices.clone();
                for &i in &changed {
                    if self.edges[i].length != old.edges[i].length {
                        matrices[i] = m.transition(self.edges[i].length * c.rate);
                    }
                }
                let cache = c.cache.as_ref().map(|source| {
                    let mut local = vec![None; self.edges.len() * 2];
                    for u in self.n..dirty.len() {
                        if dirty[u] {
                            continue;
                        }
                        for &(v, _, child_slot) in adj.neighbors(u) {
                            if dirty[v] {
                                let slot = child_slot ^ 1;
                                if let Some(prof) = &source[slot] {
                                    local[slot] = Some(Arc::clone(prof));
                                }
                            }
                        }
                    }
                    local
                });
                Class {
                    cache,
                    matrices,
                    accelerated: c.accelerated,
                    rate: c.rate,
                    log_weight: c.log_weight,
                }
            })
            .collect();
        (classes, adj)
    }
}

fn paired_step(tree: &mut Tree, score: &mut f64, m: &Model, flat: &FlatDna) -> bool {
    let base = tree.messages(flat, m);
    let mut ranked: Vec<_> = tree
        .paired()
        .into_par_iter()
        .map(|(mut t, i, j, boundary)| {
            let (mut p, adj) = t.trial_matrices(tree, &base, i, m);
            t.optimize_edge_adj(flat, m, &mut p, i, &adj, false);
            let s = t.optimize_edge_adj(flat, m, &mut p, j, &adj, false);
            (t, i, j, boundary, s)
        })
        .collect();
    ranked.sort_by(|a, b| b.4.total_cmp(&a.4));
    let cutoff = *score - 40.0;
    let keep = ranked
        .iter()
        .take(32)
        .take_while(|x| x.4 >= cutoff)
        .count()
        .max(8.min(ranked.len()));
    ranked.truncate(keep);
    let trials = ranked
        .into_par_iter()
        .map(|(mut t, i, j, boundary, mut s)| {
            let (mut p, adj) = t.trial_matrices(tree, &base, i, m);
            for _ in 0..2 {
                for e in boundary.into_iter().chain([i, j]) {
                    s = t.optimize_edge_adj(flat, m, &mut p, e, &adj, false);
                }
            }
            (t, j, s)
        })
        .collect();
    choose(tree, score, m, flat, trials)
}

fn improve(
    tree: &mut Tree,
    score: &mut f64,
    m: &Model,
    flat: &FlatDna,
    moves: Option<Vec<(Tree, usize)>>,
) -> bool {
    let moves = moves.unwrap_or_else(|| tree.neighbors());
    let base = tree.messages(flat, m);
    let ranked: Vec<_> = moves
        .into_par_iter()
        .map(|(mut t, edge)| {
            let (mut p, adj) = t.trial_matrices(tree, &base, edge, m);
            let s = t.optimize_edge_adj(flat, m, &mut p, edge, &adj, false);
            (t, edge, s)
        })
        .collect();
    choose(tree, score, m, flat, ranked)
}

fn choose(
    tree: &mut Tree,
    score: &mut f64,
    m: &Model,
    flat: &FlatDna,
    mut ranked: Vec<(Tree, usize, f64)>,
) -> bool {
    ranked.sort_by(|a, b| b.2.total_cmp(&a.2));
    let cutoff = *score - 10.0;
    let keep = ranked
        .iter()
        .take(8)
        .take_while(|x| x.2 >= cutoff)
        .count()
        .max(2.min(ranked.len()));
    ranked.truncate(keep);
    let refined: Vec<_> = ranked
        .into_par_iter()
        .map(|(mut t, e, _)| {
            let s = t.refit_local_flat(flat, m, e, false);
            (t, s)
        })
        .collect();
    let mut moved = false;
    for (t, s) in refined {
        if s > *score + 1e-8 {
            *tree = t;
            *score = s;
            moved = true;
        }
    }
    moved
}

#[test]
fn shared_messages_match_recomputation_for_all_moves() {
    use crate::data::Alignment;
    use rand::SeedableRng;
    let d=Alignment::parse(">a\nTTGTACGTA\n>b\nTAGTAAATA\n>c\nCAGCCTGTA\n>d\nGGCCTTAAC\n>e\nNTCGAACGG\n>f\nACCTGGACT\n>g\nAACCTTAGT").unwrap().patterns(0);
    let flat = FlatDna::from_patterns(&d);
    let t = d.start();
    let mut moves = t.neighbors();
    moves.extend(t.spr_band(2, 5, 50, &mut rand::rngs::StdRng::seed_from_u64(7)));
    moves.extend(t.paired().into_iter().map(|(x, i, _, _)| (x, i)));
    for name in ["JC69", "TN93+I+G4"] {
        let m = Model::new(name, &d);
        let base = t.messages(&flat, &m);
        for (mut trial, i) in moves.clone() {
            let (mut p, adj) = trial.trial_matrices(&t, &base, i, &m);
            let s = trial.optimize_edge_adj(&flat, &m, &mut p, i, &adj, false);
            assert!((s - trial.score(&d, &m, d.n)).abs() < 1e-8);
        }
    }
}

#[test]
fn gamma_cache_tracks_exact_shape() {
    for alpha in [0.1, 0.1, 1., 1.00000000001, 10., 0.1] {
        assert_eq!(gamma_means(alpha), compute_gamma_means(alpha));
    }
}

#[test]
fn gtr_rates_and_fo_frequencies_converge_monotonically() {
    use crate::data::Alignment;
    let fasta = "\
>a\nACGTTTGCAACCGGTTACGTTTGCAACCGGTTACGTTTGCAACCGGTTACGTTTGCAACCGGTT\n\
>b\nACGTTTGCATCCGGTTACGTTTGCATCCGGTTACGTTTGCATCCGGTTACGTTTGCATCCGGTT\n\
>c\nACATTTGCAACCGGTCACATTTGCAACCGGTCACATTTGCAACCGGTCACATTTGCAACCGGTC\n\
>d\nACATTCGCAACCGGTCACATTCGCAACCGGTCACATTCGCAACCGGTCACATTCGCAACCGGTC\n\
>e\nGCATTCGCAACCGGTCGCATTCGCAACCGGTCGCATTCGCAACCGGTCGCATTCGCAACCGGTC\n";
    let d = Alignment::parse(fasta).unwrap().patterns(0);
    let (_, m_emp, s_emp, _) = search(&d, "GTR+G4", 1, false);
    let (_, m_fo, s_fo, _) = search(&d, "GTR+FO+G4", 1, false);
    assert!(
        s_fo >= s_emp - 1e-4,
        "expected GTR+FO+G4 ({s_fo}) >= GTR+G4 ({s_emp})"
    );
    assert!((m_fo.pi.sum() - 1.0).abs() < 1e-9);
    assert!((m_emp.pi.sum() - 1.0).abs() < 1e-9);
}
