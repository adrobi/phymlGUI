//! Posterior Mean Site Frequency (PMSF; Wang et al., 2018) site-heterogeneous
//! amino-acid ML engine and IQ-TREE-compatible `.sitefreq` import/export.
//!
//! Each unique pattern `j` carries its own equilibrium amino-acid frequency vector
//! `pi_j` and individually normalized reversible rate matrix `Q_j(a, b) = S_{ab} pi_{j, b}`
//! (`-sum_a pi_{j,a} Q_{j,aa} = 1`), matching IQ-TREE 2 `-fs` (`+SSF`).
use crate::{
    data::{Alignment, Patterns},
    linked::{
        self, matrices, normalize_freerate,
        support::{split_correlation, tbe, tie_hash, FastRng, UfbootResult},
        topology_key,
    },
    ml::{gamma_means, maximize},
    selection::Criteria,
    tree::{Supports, Tree},
    Args,
};
use nalgebra::DMatrix as Mat;
use rand::{rngs::StdRng, Rng, SeedableRng};
use rayon::prelude::*;
use std::{
    collections::{BTreeMap, HashSet},
    fmt::Write as FmtWrite,
    fs,
    io::{self, Write as IoWrite},
    sync::{
        atomic::{AtomicUsize, Ordering},
        Arc,
    },
    time::Instant,
};

static PMSF_CACHE_CONCURRENCY: AtomicUsize = AtomicUsize::new(0);

struct PmsfCacheScope(usize);

impl PmsfCacheScope {
    fn enter(active: usize) -> Self {
        let n = active.max(1);
        PMSF_CACHE_CONCURRENCY.fetch_add(n, Ordering::Relaxed);
        Self(n)
    }
}

impl Drop for PmsfCacheScope {
    fn drop(&mut self) {
        PMSF_CACHE_CONCURRENCY.fetch_sub(self.0, Ordering::Relaxed);
    }
}

#[derive(Clone)]
struct SiteEigen {
    pi: [f64; 20],
    lambda: [f64; 20],
    // Column-major 20x20 matrices: left[20*k + i] = L_{i,k}, right[20*j + k] = R_{k,j}.
    left: [f64; 400],
    right: [f64; 400],
}

impl SiteEigen {
    fn new(exch: &[f64], raw_pi: &[f64; 20]) -> Self {
        let mut pi = [0.0_f64; 20];
        let mut sum = 0.0;
        for i in 0..20 {
            let v = raw_pi[i].max(1e-6);
            pi[i] = v;
            sum += v;
        }
        for v in &mut pi {
            *v /= sum;
        }
        let root: [f64; 20] = std::array::from_fn(|i| pi[i].sqrt());
        let mut sym = Mat::<f64>::zeros(20, 20);
        let mut idx = 0usize;
        for i in 1..20 {
            for j in 0..i {
                let r = exch[idx];
                idx += 1;
                let off = r * root[i] * root[j];
                sym[(i, j)] = off;
                sym[(j, i)] = off;
                sym[(i, i)] -= r * pi[j];
                sym[(j, j)] -= r * pi[i];
            }
        }
        let scale: f64 = -(0..20).map(|i| pi[i] * sym[(i, i)]).sum::<f64>();
        if scale > 0.0 && scale.is_finite() {
            sym /= scale;
        }
        let (vecs, vals) = linked::jacobi_eigen(sym);
        let lambda: [f64; 20] = std::array::from_fn(|k| vals[k].min(0.0));
        let mut left = [0.0_f64; 400];
        let mut right = [0.0_f64; 400];
        for k in 0..20 {
            for i in 0..20 {
                let u = vecs[(i, k)];
                left[20 * k + i] = u / root[i];
                right[20 * i + k] = u * root[i];
            }
        }
        Self {
            pi,
            lambda,
            left,
            right,
        }
    }

    /// Compute `u = R * v` for a 20-state partial vector `v`.
    #[inline]
    fn mul_right(&self, v: &[f64; 20]) -> [f64; 20] {
        let mut out = [0.0_f64; 20];
        for (j, &vj) in v.iter().enumerate() {
            if vj == 0.0 {
                continue;
            }
            let col = &self.right[20 * j..20 * j + 20];
            for k in 0..20 {
                out[k] += vj * col[k];
            }
        }
        out
    }

    /// Compute `u = R * tip_vec(mask)` directly from columns of `R`.
    #[inline]
    fn mul_right_tip(&self, mask: u32) -> [f64; 20] {
        if mask.is_power_of_two() {
            let aa = mask.trailing_zeros() as usize;
            let mut out = [0.0_f64; 20];
            out.copy_from_slice(&self.right[20 * aa..20 * aa + 20]);
            return out;
        }
        let mut out = [0.0_f64; 20];
        let mut bits = mask & ((1u32 << 20) - 1);
        while bits != 0 {
            let aa = bits.trailing_zeros() as usize;
            bits &= bits - 1;
            let col = &self.right[20 * aa..20 * aa + 20];
            for k in 0..20 {
                out[k] += col[k];
            }
        }
        out
    }

    /// Compute `P(tr) * v = L * (exp(lambda * tr) .* (R * v))`, clamped `>= 0`.
    #[inline]
    fn project_internal(&self, tr: f64, v: &[f64; 20]) -> [f64; 20] {
        let mut u = self.mul_right(v);
        for k in 0..20 {
            u[k] *= (self.lambda[k] * tr).exp();
        }
        self.mul_left_clamped(&u)
    }

    /// Compute `P(tr) * tip_vec(mask)`.
    #[inline]
    fn project_tip(&self, tr: f64, mask: u32) -> [f64; 20] {
        let mut u = self.mul_right_tip(mask);
        for k in 0..20 {
            u[k] *= (self.lambda[k] * tr).exp();
        }
        self.mul_left_clamped(&u)
    }

    #[inline]
    fn mul_left_clamped(&self, u: &[f64; 20]) -> [f64; 20] {
        let mut out = [0.0_f64; 20];
        for (k, &uk) in u.iter().enumerate() {
            if uk == 0.0 {
                continue;
            }
            let col = &self.left[20 * k..20 * k + 20];
            for i in 0..20 {
                out[i] += uk * col[i];
            }
        }
        for x in &mut out {
            *x = x.max(0.0);
        }
        out
    }
}

#[derive(Clone)]
struct PmsfProfile {
    values: Vec<[f64; 20]>,
    scale: Vec<f64>,
}

type PmsfCache = Vec<Option<Arc<PmsfProfile>>>;

struct PmsfAdj {
    entries: Vec<[(usize, usize, usize); 3]>,
    len: Vec<u8>,
}

impl PmsfAdj {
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

fn dfs_edge_order(adj: &PmsfAdj, n: usize, n_edges: usize) -> Vec<usize> {
    if n < 3 {
        return (0..n_edges).collect();
    }
    let mut order = Vec::with_capacity(n_edges);
    fn walk(u: usize, parent: usize, n: usize, adj: &PmsfAdj, order: &mut Vec<usize>) {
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

#[derive(Clone)]
struct PmsfBlock {
    n: usize,
    n_sites: usize,
    // Row-major tip masks: rows[taxon * n_sites + site].
    rows: Arc<Vec<u32>>,
    weights: Vec<f64>,
    // Per-pattern invariant probability sum_{a in shared_mask} pi_j[a].
    invariant: Arc<Vec<f64>>,
    eigens: Arc<Vec<SiteEigen>>,
    alpha: Option<f64>,
    pinv: Option<f64>,
    freerate: Option<Vec<(f64, f64)>>,
}

impl PmsfBlock {
    fn new(
        base_matrix: &str,
        data: &Patterns,
        freqs: &[[f64; 20]],
        alpha: Option<f64>,
        pinv: Option<f64>,
        freerate: Option<Vec<(f64, f64)>>,
    ) -> Self {
        assert_eq!(data.columns.len(), freqs.len());
        let exch: Vec<f64> = if base_matrix == "POISSON" {
            vec![1.0; 190]
        } else {
            matrices::load_table(base_matrix)
                .unwrap_or_else(|| panic!("unsupported PMSF base matrix: {base_matrix}"))
                .1
        };
        let n_sites = data.columns.len();
        let eigens: Vec<SiteEigen> = if n_sites >= 32 && rayon::current_num_threads() > 1 {
            freqs
                .par_iter()
                .map(|pi| SiteEigen::new(&exch, pi))
                .collect()
        } else {
            freqs.iter().map(|pi| SiteEigen::new(&exch, pi)).collect()
        };
        let mut rows = vec![0u32; data.n * n_sites];
        let mut weights = Vec::with_capacity(n_sites);
        let mut invariant = Vec::with_capacity(n_sites);
        for (j, (col, w)) in data.columns.iter().enumerate() {
            weights.push(*w as f64);
            let mut shared = (1u32 << 20) - 1;
            for (t, &mask) in col.iter().enumerate() {
                rows[t * n_sites + j] = mask;
                shared &= mask;
            }
            let mut p_inv = 0.0;
            let mut bits = shared;
            while bits != 0 {
                let aa = bits.trailing_zeros() as usize;
                bits &= bits - 1;
                p_inv += eigens[j].pi[aa];
            }
            invariant.push(p_inv);
        }
        Self {
            n: data.n,
            n_sites,
            rows: Arc::new(rows),
            weights,
            invariant: Arc::new(invariant),
            eigens: Arc::new(eigens),
            alpha,
            pinv,
            freerate,
        }
    }

    fn with_weights(&self, weights: Vec<f64>) -> Self {
        Self {
            n: self.n,
            n_sites: self.n_sites,
            rows: Arc::clone(&self.rows),
            weights,
            invariant: Arc::clone(&self.invariant),
            eigens: Arc::clone(&self.eigens),
            alpha: self.alpha,
            pinv: self.pinv,
            freerate: self.freerate.clone(),
        }
    }

    #[inline]
    fn row(&self, taxon: usize) -> &[u32] {
        let start = taxon * self.n_sites;
        &self.rows[start..start + self.n_sites]
    }

    /// Variable rate categories `(rate, weight)` (excluding invariant class, handled via `self.pinv`).
    fn var_classes(&self) -> Vec<(f64, f64)> {
        let var = 1.0 - self.pinv.unwrap_or(0.0);
        if let Some(fr) = &self.freerate {
            fr.iter().map(|&(r, w)| (r / var, w * var)).collect()
        } else if let Some(al) = self.alpha {
            let means = gamma_means(al);
            let w = var / 4.0;
            means.into_iter().map(|r| (r / var, w)).collect()
        } else {
            vec![(1.0 / var, var)]
        }
    }

    fn rate_param_count(&self) -> usize {
        usize::from(self.pinv.is_some())
            + if let Some(fr) = &self.freerate {
                2 * fr.len() - 2
            } else {
                usize::from(self.alpha.is_some())
            }
    }

    #[allow(clippy::too_many_arguments)]
    fn profile_adj(
        &self,
        tree: &Tree,
        u: usize,
        parent: usize,
        slot: Option<usize>,
        adj: &PmsfAdj,
        rate: f64,
        cache: &mut Option<PmsfCache>,
    ) -> Arc<PmsfProfile> {
        if let Some(s) = slot {
            if let Some(hit) = cache.as_ref().and_then(|c| c[s].as_ref()) {
                return Arc::clone(hit);
            }
        }
        let m = self.n_sites;
        if u < self.n {
            let ru = self.row(u);
            let values = ru
                .iter()
                .map(|&mask| std::array::from_fn(|i| f64::from(mask & (1u32 << i) != 0)))
                .collect();
            return Arc::new(PmsfProfile {
                values,
                scale: vec![0.0; m],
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
            let tr1 = tree.edges[e1].length * rate;
            let tr2 = tree.edges[e2].length * rate;
            let mut values = Vec::with_capacity(m);
            let mut scale = Vec::with_capacity(m);
            if v1 < self.n && v2 < self.n {
                let r1 = self.row(v1);
                let r2 = self.row(v2);
                for j in 0..m {
                    let eig = &self.eigens[j];
                    let p1 = eig.project_tip(tr1, r1[j]);
                    let p2 = eig.project_tip(tr2, r2[j]);
                    let mut x = [0.0_f64; 20];
                    let mut mx = 0.0_f64;
                    for i in 0..20 {
                        let v = p1[i] * p2[i];
                        x[i] = v;
                        if v > mx {
                            mx = v;
                        }
                    }
                    if mx > 0.0 {
                        let inv = 1.0 / mx;
                        for v in &mut x {
                            *v *= inv;
                        }
                        scale.push(mx.ln());
                    } else {
                        scale.push(0.0);
                    }
                    values.push(x);
                }
            } else if v1 < self.n || v2 < self.n {
                let (vl, trl, vi, tri, si) = if v1 < self.n {
                    (v1, tr1, v2, tr2, s2)
                } else {
                    (v2, tr2, v1, tr1, s1)
                };
                let child = self.profile_adj(tree, vi, u, Some(si), adj, rate, cache);
                let rl = self.row(vl);
                for j in 0..m {
                    let eig = &self.eigens[j];
                    let pl = eig.project_tip(trl, rl[j]);
                    let pi = eig.project_internal(tri, &child.values[j]);
                    let mut x = [0.0_f64; 20];
                    let mut mx = 0.0_f64;
                    for i in 0..20 {
                        let v = pl[i] * pi[i];
                        x[i] = v;
                        if v > mx {
                            mx = v;
                        }
                    }
                    let mut sc = child.scale[j];
                    if mx > 0.0 {
                        let inv = 1.0 / mx;
                        for v in &mut x {
                            *v *= inv;
                        }
                        sc += mx.ln();
                    }
                    values.push(x);
                    scale.push(sc);
                }
            } else {
                let c1 = self.profile_adj(tree, v1, u, Some(s1), adj, rate, cache);
                let c2 = self.profile_adj(tree, v2, u, Some(s2), adj, rate, cache);
                for j in 0..m {
                    let eig = &self.eigens[j];
                    let p1 = eig.project_internal(tr1, &c1.values[j]);
                    let p2 = eig.project_internal(tr2, &c2.values[j]);
                    let mut x = [0.0_f64; 20];
                    let mut mx = 0.0_f64;
                    for i in 0..20 {
                        let v = p1[i] * p2[i];
                        x[i] = v;
                        if v > mx {
                            mx = v;
                        }
                    }
                    let mut sc = c1.scale[j] + c2.scale[j];
                    if mx > 0.0 {
                        let inv = 1.0 / mx;
                        for v in &mut x {
                            *v *= inv;
                        }
                        sc += mx.ln();
                    }
                    values.push(x);
                    scale.push(sc);
                }
            }
            Arc::new(PmsfProfile { values, scale })
        } else {
            let mut values = vec![[1.0_f64; 20]; m];
            let mut scale = vec![0.0_f64; m];
            for &(v, e, s) in &kids[..count] {
                let tr = tree.edges[e].length * rate;
                if v < self.n {
                    let rv = self.row(v);
                    for j in 0..m {
                        let pv = self.eigens[j].project_tip(tr, rv[j]);
                        for i in 0..20 {
                            values[j][i] *= pv[i];
                        }
                    }
                } else {
                    let child = self.profile_adj(tree, v, u, Some(s), adj, rate, cache);
                    for j in 0..m {
                        let pv = self.eigens[j].project_internal(tr, &child.values[j]);
                        for i in 0..20 {
                            values[j][i] *= pv[i];
                        }
                        scale[j] += child.scale[j];
                    }
                }
            }
            for (x, s) in values.iter_mut().zip(&mut scale) {
                let mx = x.iter().copied().fold(0.0_f64, f64::max);
                if mx > 0.0 {
                    let inv = 1.0 / mx;
                    for v in x.iter_mut() {
                        *v *= inv;
                    }
                    *s += mx.ln();
                }
            }
            Arc::new(PmsfProfile { values, scale })
        };
        if let Some(s) = slot {
            if let Some(c) = cache {
                c[s] = Some(Arc::clone(&result));
            }
        }
        result
    }

    fn invalidate_adj(
        node: usize,
        parent: usize,
        adj: &PmsfAdj,
        cache: &mut [Option<Arc<PmsfProfile>>],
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

    fn site_log_likelihoods(&self, tree: &Tree) -> Vec<f64> {
        let adj = PmsfAdj::build(tree);
        let classes = self.var_classes();
        let root = tree.n;
        let eval_class = |&(rate, weight): &(f64, f64)| -> Vec<f64> {
            let log_w = weight.ln();
            let prof = self.profile_adj(tree, root, usize::MAX, None, &adj, rate, &mut None);
            (0..self.n_sites)
                .map(|j| {
                    let pi = &self.eigens[j].pi;
                    let v = &prof.values[j];
                    let dot: f64 = (0..20).map(|i| pi[i] * v[i]).sum();
                    log_w + prof.scale[j] + dot.max(0.0).ln()
                })
                .collect()
        };
        let per_class: Vec<Vec<f64>> =
            if classes.len() > 1 && self.n_sites >= 32 && rayon::current_num_threads() > 1 {
                classes.par_iter().map(eval_class).collect()
            } else {
                classes.iter().map(eval_class).collect()
            };
        let pinv = self.pinv.unwrap_or(0.0);
        let mut out = Vec::with_capacity(self.n_sites);
        for j in 0..self.n_sites {
            let inv_log = if pinv > 0.0 && self.invariant[j] > 0.0 {
                (pinv * self.invariant[j]).ln()
            } else {
                f64::NEG_INFINITY
            };
            let mx = per_class.iter().fold(inv_log, |acc, v| acc.max(v[j]));
            if !mx.is_finite() {
                out.push(mx);
                continue;
            }
            let mut sum = (inv_log - mx).exp();
            for v in &per_class {
                sum += (v[j] - mx).exp();
            }
            out.push(mx + sum.ln());
        }
        out
    }

    fn score(&self, tree: &Tree) -> f64 {
        self.site_log_likelihoods(tree)
            .iter()
            .zip(&self.weights)
            .map(|(&ll, &w)| w * ll)
            .sum()
    }

    fn make_caches(&self, tree: &Tree) -> Vec<Option<PmsfCache>> {
        let classes = self.var_classes();
        let cached_slots = 3usize.saturating_mul(tree.n.saturating_sub(2)).max(1) * classes.len();
        let bytes = self
            .n_sites
            .saturating_mul(168)
            .saturating_mul(cached_slots);
        let budget_mib = std::env::var("PHYRUST_CACHE_MIB")
            .ok()
            .and_then(|v| v.parse::<usize>().ok())
            .unwrap_or(512);
        let active = PMSF_CACHE_CONCURRENCY.load(Ordering::Relaxed).max(1);
        let limit = budget_mib.saturating_mul(1024 * 1024) / active;
        let enable = !cfg!(feature = "reference") && bytes < limit;
        classes
            .iter()
            .map(|_| enable.then(|| vec![None; tree.edges.len() * 2]))
            .collect()
    }

    fn messages(&self, tree: &Tree) -> Vec<Option<PmsfCache>> {
        let adj = PmsfAdj::build(tree);
        let classes = self.var_classes();
        let mut caches = self.make_caches(tree);
        let fill = |(&(rate, _), cache): (&(f64, f64), &mut Option<PmsfCache>)| {
            if cache.is_none() {
                return;
            }
            for (ei, e) in tree.edges.iter().enumerate() {
                let [a, b] = e.ends;
                for (u, v, slot) in [(a, b, 2 * ei), (b, a, 2 * ei + 1)] {
                    if u >= self.n && cache.as_ref().unwrap()[slot].is_none() {
                        self.profile_adj(tree, u, v, Some(slot), &adj, rate, cache);
                    }
                }
            }
        };
        if classes.len() > 1 && self.n_sites >= 32 && rayon::current_num_threads() > 1 {
            classes.par_iter().zip(caches.par_iter_mut()).for_each(fill);
        } else {
            classes.iter().zip(caches.iter_mut()).for_each(fill);
        }
        caches
    }

    fn trial_caches(
        &self,
        trial: &Tree,
        old: &Tree,
        base: &[Option<PmsfCache>],
        edge: usize,
    ) -> (Vec<Option<PmsfCache>>, PmsfAdj) {
        let adj = PmsfAdj::build(trial);
        let mut dirty = vec![false; 2 * trial.n - 2];
        for (a, b) in trial.edges.iter().zip(&old.edges) {
            if a.ends != b.ends || a.length != b.length {
                for x in a.ends.into_iter().chain(b.ends) {
                    dirty[x] = true;
                }
            }
        }
        fn mark(u: usize, parent: usize, adj: &PmsfAdj, dirty: &mut [bool]) {
            for &(v, _, _) in adj.neighbors(u) {
                if v != parent {
                    mark(v, u, adj, dirty);
                    dirty[u] |= dirty[v];
                }
            }
        }
        let [a, b] = trial.edges[edge].ends;
        dirty[a] = true;
        dirty[b] = true;
        mark(a, b, &adj, &mut dirty);
        mark(b, a, &adj, &mut dirty);
        let caches = base
            .iter()
            .map(|c| {
                c.as_ref().map(|source| {
                    let mut local = vec![None; trial.edges.len() * 2];
                    for u in trial.n..dirty.len() {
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
                })
            })
            .collect();
        (caches, adj)
    }

    /// Optimize branch `edge_idx` using analytical 1st/2nd derivatives (bounded Newton-Raphson
    /// with Brent fallback) across the <= 4 rate classes.
    fn optimize_edge(
        &self,
        tree: &mut Tree,
        caches: &mut [Option<PmsfCache>],
        edge_idx: usize,
        adj: &PmsfAdj,
        parallel_classes: bool,
    ) -> f64 {
        let [a, b] = tree.edges[edge_idx].ends;
        let slot_a = 2 * edge_idx;
        let slot_b = 2 * edge_idx + 1;
        let m = self.n_sites;
        let classes = self.var_classes();
        let pinv = self.pinv.unwrap_or(0.0);

        // Per-class coefficients c_{k,j}[s] = (R_j L_a[j])[s] * (R_j L_b[j])[s] and log-scales.
        let build_class = |(&(rate, weight), cache): (&(f64, f64), &mut Option<PmsfCache>)| -> (f64, Vec<[f64; 20]>, Vec<f64>) {
            let log_w = weight.ln();
            let mut coeff = Vec::with_capacity(m);
            let mut scales = Vec::with_capacity(m);
            if a < self.n && b >= self.n {
                let right = self.profile_adj(tree, b, a, Some(slot_b), adj, rate, cache);
                let ra = self.row(a);
                for j in 0..m {
                    let eig = &self.eigens[j];
                    let la = eig.mul_right_tip(ra[j]);
                    let lb = eig.mul_right(&right.values[j]);
                    coeff.push(std::array::from_fn(|s| la[s] * lb[s]));
                    scales.push(right.scale[j] + log_w);
                }
            } else if b < self.n && a >= self.n {
                let left = self.profile_adj(tree, a, b, Some(slot_a), adj, rate, cache);
                let rb = self.row(b);
                for j in 0..m {
                    let eig = &self.eigens[j];
                    let la = eig.mul_right(&left.values[j]);
                    let lb = eig.mul_right_tip(rb[j]);
                    coeff.push(std::array::from_fn(|s| la[s] * lb[s]));
                    scales.push(left.scale[j] + log_w);
                }
            } else if a < self.n && b < self.n {
                let ra = self.row(a);
                let rb = self.row(b);
                for j in 0..m {
                    let eig = &self.eigens[j];
                    let la = eig.mul_right_tip(ra[j]);
                    let lb = eig.mul_right_tip(rb[j]);
                    coeff.push(std::array::from_fn(|s| la[s] * lb[s]));
                    scales.push(log_w);
                }
            } else {
                let left = self.profile_adj(tree, a, b, Some(slot_a), adj, rate, cache);
                let right = self.profile_adj(tree, b, a, Some(slot_b), adj, rate, cache);
                for j in 0..m {
                    let eig = &self.eigens[j];
                    let la = eig.mul_right(&left.values[j]);
                    let lb = eig.mul_right(&right.values[j]);
                    coeff.push(std::array::from_fn(|s| la[s] * lb[s]));
                    scales.push(left.scale[j] + right.scale[j] + log_w);
                }
            }
            (rate, coeff, scales)
        };

        let mut var_classes: Vec<(f64, Vec<[f64; 20]>, Vec<f64>)> =
            if parallel_classes && classes.len() > 1 && m >= 64 && rayon::current_num_threads() > 1
            {
                classes
                    .par_iter()
                    .zip(caches.par_iter_mut())
                    .map(build_class)
                    .collect()
            } else {
                classes
                    .iter()
                    .zip(caches.iter_mut())
                    .map(build_class)
                    .collect()
            };

        let mut max_scale = vec![f64::NEG_INFINITY; m];
        let mut inv_probs = vec![0.0_f64; m];
        let mut inv_scales = vec![f64::NEG_INFINITY; m];
        if pinv > 0.0 {
            let log_pinv = pinv.ln();
            for j in 0..m {
                if self.invariant[j] > 0.0 {
                    inv_probs[j] = self.invariant[j];
                    inv_scales[j] = log_pinv;
                    max_scale[j] = log_pinv;
                }
            }
        }
        for (_, _, scales) in &var_classes {
            for (mx, &s) in max_scale.iter_mut().zip(scales) {
                if s > *mx {
                    *mx = s;
                }
            }
        }
        for j in 0..m {
            if inv_scales[j].is_finite() {
                inv_probs[j] *= (inv_scales[j] - max_scale[j]).exp();
            }
        }
        for (_, _, scales) in &mut var_classes {
            for (s, &mx) in scales.iter_mut().zip(&max_scale) {
                *s = (*s - mx).exp();
            }
        }

        let eval_site_ll = |length: f64| -> f64 {
            let mut sum = 0.0;
            for j in 0..m {
                let lam = &self.eigens[j].lambda;
                let mut prob = inv_probs[j];
                for (rate, coeff, weights) in &var_classes {
                    let tr = length * *rate;
                    let c = &coeff[j];
                    let mut vp = 0.0;
                    for s in 0..20 {
                        vp += c[s] * (lam[s] * tr).exp();
                    }
                    prob += weights[j] * vp.max(0.0);
                }
                sum += self.weights[j] * prob.ln();
            }
            sum
        };

        let derivs = |length: f64| -> Option<[f64; 3]> {
            let mut out = [0.0; 3];
            for j in 0..m {
                let lam = &self.eigens[j].lambda;
                let mut prob = inv_probs[j];
                let mut g = 0.0;
                let mut h = 0.0;
                for (rate, coeff, weights) in &var_classes {
                    let r = *rate;
                    let tr = length * r;
                    let c = &coeff[j];
                    let mut vp = 0.0;
                    let mut vg = 0.0;
                    let mut vh = 0.0;
                    for s in 0..20 {
                        let lr = lam[s] * r;
                        let e0 = (lr * length).exp();
                        let _ = tr;
                        let ce = c[s] * e0;
                        vp += ce;
                        let g1 = ce * lr;
                        vg += g1;
                        vh += g1 * lr;
                    }
                    if !(vp > 0.0 && vp.is_finite()) {
                        return None;
                    }
                    let w = weights[j];
                    prob += w * vp;
                    g += w * vg;
                    h += w * vh;
                }
                let inv_p = 1.0 / prob;
                let gg = g * inv_p;
                let wt = self.weights[j];
                out[0] += wt * prob.ln();
                out[1] += wt * gg;
                out[2] += wt * (h * inv_p - gg * gg);
            }
            out.iter().all(|v| v.is_finite()).then_some(out)
        };

        let (length, raw_score) = match newton_1d(tree.edges[edge_idx].length, derivs) {
            Ok(best) => best,
            Err(start) => {
                let x = maximize(start, 1e-7, 10.0, eval_site_ll);
                (x, eval_site_ll(x))
            }
        };
        tree.edges[edge_idx].length = length;
        for cache in caches.iter_mut().flatten() {
            Self::invalidate_adj(a, b, adj, cache);
            Self::invalidate_adj(b, a, adj, cache);
        }
        raw_score
            + max_scale
                .iter()
                .zip(&self.weights)
                .map(|(&s, &w)| s * w)
                .sum::<f64>()
    }

    fn sweep(&self, tree: &mut Tree) -> f64 {
        let adj = PmsfAdj::build(tree);
        let order = dfs_edge_order(&adj, tree.n, tree.edges.len());
        let mut caches = self.make_caches(tree);
        let mut score = f64::NEG_INFINITY;
        for e in order {
            score = self.optimize_edge(tree, &mut caches, e, &adj, true);
        }
        score
    }

    fn refit_local(&self, tree: &mut Tree, edge: usize, parallel_classes: bool) -> f64 {
        let adj = PmsfAdj::build(tree);
        let [a, b] = tree.edges[edge].ends;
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
        let mut caches = self.make_caches(tree);
        for &i in &nearby[..count] {
            self.optimize_edge(tree, &mut caches, i, &adj, parallel_classes);
        }
        self.optimize_edge(tree, &mut caches, edge, &adj, parallel_classes)
    }

    fn update_rates(&mut self, tree: &Tree) {
        if let Some(a) = self.alpha {
            let best = maximize(a, 0.1, 50.0, |v| {
                self.alpha = Some(v);
                self.score(tree)
            });
            self.alpha = Some(best);
        }
        if let Some(mut cats) = self.freerate.clone() {
            let k = cats.len();
            for idx in 0..k {
                let base_r = cats[idx].0.max(1e-3);
                let best_r = maximize(base_r, 1e-3, 50.0, |v| {
                    let mut trial = cats.clone();
                    trial[idx].0 = v;
                    normalize_freerate(&mut trial);
                    self.freerate = Some(trial);
                    self.score(tree)
                });
                cats[idx].0 = best_r;
                normalize_freerate(&mut cats);
            }
            for idx in 0..k {
                let base_w = cats[idx].1.max(1e-3);
                let best_w = maximize(base_w, 1e-3, 0.99, |v| {
                    let mut trial = cats.clone();
                    trial[idx].1 = v;
                    normalize_freerate(&mut trial);
                    self.freerate = Some(trial);
                    self.score(tree)
                });
                cats[idx].1 = best_w;
                normalize_freerate(&mut cats);
            }
            self.freerate = Some(cats);
        }
        if let Some(p) = self.pinv {
            let mut eval = |v| {
                self.pinv = Some(v);
                self.score(tree)
            };
            let best = maximize(p.max(1e-6), 1e-6, 0.99, &mut eval);
            self.pinv = Some(if eval(0.0) >= eval(best) { 0.0 } else { best });
        }
    }

    fn improve(&self, tree: &mut Tree, score: &mut f64, moves: Option<Vec<(Tree, usize)>>) -> bool {
        let moves = moves.unwrap_or_else(|| tree.neighbors());
        let base = self.messages(tree);
        let mut ranked: Vec<(Tree, usize, f64)> = moves
            .into_par_iter()
            .map(|(mut t, edge)| {
                let (mut caches, adj) = self.trial_caches(&t, tree, &base, edge);
                let s = self.optimize_edge(&mut t, &mut caches, edge, &adj, false);
                (t, edge, s)
            })
            .collect();
        ranked.sort_by(|a, b| b.2.total_cmp(&a.2));
        let cutoff = *score - 10.0;
        let keep = ranked
            .iter()
            .take(8)
            .take_while(|x| x.2 >= cutoff)
            .count()
            .max(2.min(ranked.len()));
        ranked.truncate(keep);
        let refined: Vec<(Tree, f64)> = ranked
            .into_par_iter()
            .map(|(mut t, e, _)| {
                let s = self.refit_local(&mut t, e, false);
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

    fn optimize_tree(
        &self,
        mut tree: Tree,
        spr: bool,
        seed: u64,
        opt_rates: bool,
    ) -> (Tree, PmsfBlock, f64) {
        let mut block = self.clone();
        let mut rng = StdRng::seed_from_u64(seed);
        let mut score = block.score(&tree);
        for pass in 0..10 {
            let prev = score;
            block.sweep(&mut tree);
            if opt_rates && pass <= 2 {
                block.update_rates(&tree);
            }
            score = block.score(&tree);
            let moved = block.improve(&mut tree, &mut score, None);
            let mut spr_moved = false;
            if spr && (!moved || pass == 9) {
                for (lo, hi) in [(2, 2), (3, 4), (4, 6)] {
                    let limit = if block.n < 32 { 160 } else { 96 };
                    let moves = tree.spr_band(lo, hi, limit, &mut rng);
                    if block.improve(&mut tree, &mut score, Some(moves)) {
                        spr_moved = true;
                        break;
                    }
                }
            }
            if !moved && !spr_moved && score - prev < 1e-5 {
                break;
            }
            if score - prev < 1e-6 {
                break;
            }
        }
        block.sweep(&mut tree);
        score = block.score(&tree);
        (tree, block, score)
    }

    /// Local NNI branch support (`abayes` in [0, 1] or `sh-alrt` in [0, 100]).
    fn local_branch_supports(&self, tree: &Tree, method: &str) -> BTreeMap<Vec<usize>, f64> {
        let base_site_ll = self.site_log_likelihoods(tree);
        let base_total: f64 = base_site_ll
            .iter()
            .zip(&self.weights)
            .map(|(&l, &w)| w * l)
            .sum();
        let base_msgs = self.messages(tree);
        let internal_edges: Vec<usize> = (0..tree.edges.len())
            .filter(|&e| {
                let [a, b] = tree.edges[e].ends;
                a >= tree.n && b >= tree.n
            })
            .collect();
        let eval_edge = |&e: &usize| -> (Vec<usize>, f64) {
            let [a, b] = tree.edges[e].ends;
            let split = tree.split(a, b);
            let nni_trees = tree.around(e);
            if nni_trees.len() != 2 {
                return (split, if method == "abayes" { 1.0 } else { 100.0 });
            }
            let mut alt_lls = Vec::with_capacity(2);
            let mut alt_sites = Vec::with_capacity(2);
            for (mut cand, _) in nni_trees {
                let (mut caches, adj) = self.trial_caches(&cand, tree, &base_msgs, e);
                self.optimize_edge(&mut cand, &mut caches, e, &adj, false);
                cand.edges[e].length = cand.edges[e].length.clamp(1e-7, 10.0);
                let s_ll = self.site_log_likelihoods(&cand);
                let tot: f64 = s_ll.iter().zip(&self.weights).map(|(&l, &w)| w * l).sum();
                alt_lls.push(tot);
                alt_sites.push(s_ll);
            }
            if method == "abayes" {
                let scores = [base_total, alt_lls[0], alt_lls[1]];
                let mx = scores.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let p0 = (scores[0] - mx).exp();
                let denom: f64 = scores.iter().map(|&s| (s - mx).exp()).sum();
                let post = if denom > 0.0 { p0 / denom } else { 1.0 / 3.0 };
                (split, post.clamp(0.0, 1.0))
            } else {
                // SH-aLRT with 1000 RELL replicates.
                let mut rng = StdRng::seed_from_u64(1337 + e as u64);
                let best_alt = if alt_lls[0] >= alt_lls[1] { 0 } else { 1 };
                let obs_delta = (base_total - alt_lls[best_alt]).max(0.0);
                let m = self.n_sites;
                // Expand pattern indices for multinomial site resampling.
                let mut site_idx = Vec::new();
                for (j, &w) in self.weights.iter().enumerate() {
                    let cnt = w.round() as usize;
                    for _ in 0..cnt {
                        site_idx.push(j);
                    }
                }
                let n_tot = site_idx.len();
                let mut wins = 0usize;
                let reps = 1000usize;
                let mut counts = vec![0u32; m];
                for _ in 0..reps {
                    counts.fill(0);
                    for _ in 0..n_tot {
                        let pat = site_idx[rng.gen_range(0..n_tot)];
                        counts[pat] += 1;
                    }
                    let mut s0 = 0.0;
                    let mut s1 = 0.0;
                    let mut s2 = 0.0;
                    for j in 0..m {
                        let c = counts[j] as f64;
                        if c > 0.0 {
                            s0 += c * base_site_ll[j];
                            s1 += c * alt_sites[0][j];
                            s2 += c * alt_sites[1][j];
                        }
                    }
                    let c0 = s0 - base_total;
                    let c1 = s1 - alt_lls[0];
                    let c2 = s2 - alt_lls[1];
                    let mx_c = c0.max(c1).max(c2);
                    let null_stat = (mx_c - c0).max(0.0);
                    if obs_delta >= null_stat {
                        wins += 1;
                    }
                }
                (split, 100.0 * wins as f64 / reps as f64)
            }
        };
        if internal_edges.len() > 1 && rayon::current_num_threads() > 1 {
            internal_edges.par_iter().map(eval_edge).collect()
        } else {
            internal_edges.iter().map(eval_edge).collect()
        }
    }

    /// Ultrafast Bootstrap (`--support ufb`) under the site-heterogeneous PMSF model
    /// using bootstrap-guided frontier expansion and streaming RELL.
    fn ufboot(&self, tree: &Tree, replicates: usize) -> UfbootResult {
        let reps = replicates.max(100);
        if tree.n < 4 {
            return UfbootResult {
                tree: tree.clone(),
                support: BTreeMap::new(),
                boot_trees: Vec::new(),
                pool_size: 1,
                rounds: 0,
                corr: 1.0,
            };
        }
        let m = self.n_sites;
        let mut s2p = Vec::new();
        for (j, &w) in self.weights.iter().enumerate() {
            let cnt = w.round() as usize;
            s2p.extend(std::iter::repeat_n(j as u32, cnt));
        }
        let total_sites = s2p.len();
        let build_rep = |r: usize| -> Vec<u32> {
            let mut rng = FastRng::new(
                0x0F80_0726_u64.wrapping_add((r as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)),
            );
            let mut counts = vec![0u32; m];
            for _ in 0..total_sites {
                counts[s2p[rng.range(total_sites)] as usize] += 1;
            }
            counts
        };
        let rell: Vec<Vec<u32>> = if reps >= 64 && rayon::current_num_threads() > 1 {
            (0..reps).into_par_iter().map(build_rep).collect()
        } else {
            (0..reps).map(build_rep).collect()
        };

        let mut seen: HashSet<Vec<usize>> = HashSet::new();
        let mut pool_trees: Vec<Tree> = Vec::new();
        let mut pool_splits: Vec<Option<Vec<Vec<usize>>>> = Vec::new();
        let mut pool_scores: Vec<f64> = Vec::new();
        let mut best_boot_score = vec![f64::NEG_INFINITY; reps];
        let mut best_boot_tree = vec![0usize; reps];
        let mut best_boot_ties = vec![0u32; reps];
        let mut best_ml_idx = 0usize;
        let mut best_ml_score = f64::NEG_INFINITY;
        let mut expanded: HashSet<usize> = HashSet::new();

        let submit = |cands: Vec<(Tree, f64, Vec<f64>)>,
                      seen: &mut HashSet<Vec<usize>>,
                      pool_trees: &mut Vec<Tree>,
                      pool_splits: &mut Vec<Option<Vec<Vec<usize>>>>,
                      pool_scores: &mut Vec<f64>,
                      best_boot_score: &mut [f64],
                      best_boot_tree: &mut [usize],
                      best_boot_ties: &mut [u32],
                      best_ml_idx: &mut usize,
                      best_ml_score: &mut f64| {
            let mut batch: Vec<(usize, Vec<f64>)> = Vec::new();
            for (t, s, sll) in cands {
                if !s.is_finite() || !seen.insert(topology_key(&t)) {
                    continue;
                }
                let idx = pool_trees.len();
                pool_trees.push(t);
                pool_splits.push(None);
                pool_scores.push(s);
                if s > *best_ml_score + 1e-8 {
                    *best_ml_score = s;
                    *best_ml_idx = idx;
                }
                batch.push((idx, sll));
            }
            if batch.is_empty() {
                return;
            }
            let update = |(r, ((bs, bt), ties)): (usize, ((&mut f64, &mut usize), &mut u32))| {
                let w = &rell[r];
                for (idx, sll) in &batch {
                    let mut sum = 0.0_f64;
                    for (&c, &x) in w.iter().zip(sll.iter()) {
                        if c != 0 {
                            sum += c as f64 * x;
                        }
                    }
                    if !sum.is_finite() {
                        continue;
                    }
                    if sum > *bs + 1e-9 {
                        *bs = sum;
                        *bt = *idx;
                        *ties = 1;
                    } else if (sum - *bs).abs() <= 1e-9 {
                        *ties += 1;
                        if tie_hash(r, *idx).is_multiple_of(*ties as u64) {
                            *bt = *idx;
                        }
                    }
                }
            };
            if reps >= 64 && rayon::current_num_threads() > 1 {
                best_boot_score
                    .par_iter_mut()
                    .zip(best_boot_tree.par_iter_mut())
                    .zip(best_boot_ties.par_iter_mut())
                    .enumerate()
                    .for_each(update);
            } else {
                best_boot_score
                    .iter_mut()
                    .zip(best_boot_tree.iter_mut())
                    .zip(best_boot_ties.iter_mut())
                    .enumerate()
                    .for_each(update);
            }
        };

        let eval_shell = |parent: &Tree, seen: &HashSet<Vec<usize>>, cutoff: f64| {
            let base_msgs = self.messages(parent);
            let internal: Vec<usize> = (0..parent.edges.len())
                .filter(|&e| {
                    let [a, b] = parent.edges[e].ends;
                    a >= parent.n && b >= parent.n
                })
                .collect();
            let eval_one = |&e: &usize| -> Vec<(Tree, f64, Vec<f64>)> {
                let mut out = Vec::new();
                for (mut cand, _) in parent.around(e) {
                    if seen.contains(&topology_key(&cand)) {
                        continue;
                    }
                    let (mut caches, adj) = self.trial_caches(&cand, parent, &base_msgs, e);
                    let s = self.optimize_edge(&mut cand, &mut caches, e, &adj, false);
                    cand.edges[e].length = cand.edges[e].length.clamp(1e-7, 10.0);
                    if !s.is_finite() || s < cutoff {
                        continue;
                    }
                    let sll = self.site_log_likelihoods(&cand);
                    let tot: f64 = sll.iter().zip(&self.weights).map(|(&l, &w)| w * l).sum();
                    out.push((cand, tot, sll));
                }
                out
            };
            if internal.len() > 1 && rayon::current_num_threads() > 1 {
                internal.par_iter().flat_map(eval_one).collect::<Vec<_>>()
            } else {
                internal.iter().flat_map(eval_one).collect::<Vec<_>>()
            }
        };

        let split_freqs = |range: std::ops::Range<usize>,
                           best_boot_tree: &[usize],
                           pool_trees: &[Tree],
                           pool_splits: &mut [Option<Vec<Vec<usize>>>]| {
            let len = range.len();
            let mut tc: BTreeMap<usize, usize> = BTreeMap::new();
            for &idx in &best_boot_tree[range] {
                *tc.entry(idx).or_default() += 1;
            }
            let mut sc: BTreeMap<Vec<usize>, usize> = BTreeMap::new();
            for (idx, cnt) in tc {
                let sp = pool_splits[idx].get_or_insert_with(|| pool_trees[idx].splits());
                for s in sp.iter() {
                    *sc.entry(s.clone()).or_default() += cnt;
                }
            }
            sc.into_iter()
                .map(|(s, c)| (s, c as f64 / len.max(1) as f64))
                .collect::<BTreeMap<_, _>>()
        };

        // Wave 0: ML tree + all 1-step NNI neighbors.
        let ml_sll = self.site_log_likelihoods(tree);
        let ml_tot: f64 = ml_sll.iter().zip(&self.weights).map(|(&l, &w)| w * l).sum();
        submit(
            vec![(tree.clone(), ml_tot, ml_sll)],
            &mut seen,
            &mut pool_trees,
            &mut pool_splits,
            &mut pool_scores,
            &mut best_boot_score,
            &mut best_boot_tree,
            &mut best_boot_ties,
            &mut best_ml_idx,
            &mut best_ml_score,
        );
        expanded.insert(0);
        let shell0 = eval_shell(tree, &seen, f64::NEG_INFINITY);
        submit(
            shell0,
            &mut seen,
            &mut pool_trees,
            &mut pool_splits,
            &mut pool_scores,
            &mut best_boot_score,
            &mut best_boot_tree,
            &mut best_boot_ties,
            &mut best_ml_idx,
            &mut best_ml_score,
        );

        // Frontier waves 1..=6.
        let mut rounds_done = 0usize;
        let mut last_corr = f64::NAN;
        let mut prev_freqs = split_freqs(0..reps, &best_boot_tree, &pool_trees, &mut pool_splits);
        if tree.n > 4 {
            for wave in 1..=6 {
                let mut wc: BTreeMap<usize, usize> = BTreeMap::new();
                for &idx in &best_boot_tree {
                    *wc.entry(idx).or_default() += 1;
                }
                let mut frontier: Vec<(usize, usize)> = wc
                    .into_iter()
                    .filter(|&(idx, c)| c >= 1 && !expanded.contains(&idx))
                    .collect();
                frontier.sort_by(|&(ia, ca), &(ib, cb)| {
                    cb.cmp(&ca)
                        .then_with(|| pool_scores[ib].total_cmp(&pool_scores[ia]))
                });
                frontier.truncate(4);
                if frontier.is_empty() {
                    break;
                }
                rounds_done = wave;
                for (idx, _) in frontier {
                    expanded.insert(idx);
                    let parent = pool_trees[idx].clone();
                    let cutoff = (pool_scores[idx] - 40.0).min(best_ml_score - 80.0);
                    let cands = eval_shell(&parent, &seen, cutoff);
                    submit(
                        cands,
                        &mut seen,
                        &mut pool_trees,
                        &mut pool_splits,
                        &mut pool_scores,
                        &mut best_boot_score,
                        &mut best_boot_tree,
                        &mut best_boot_ties,
                        &mut best_ml_idx,
                        &mut best_ml_score,
                    );
                }
                let cur_freqs =
                    split_freqs(0..reps, &best_boot_tree, &pool_trees, &mut pool_splits);
                let r_conv = split_correlation(&prev_freqs, &cur_freqs);
                last_corr = r_conv;
                prev_freqs = cur_freqs;
                if wave >= 2 && r_conv >= 0.995 {
                    break;
                }
            }
        }

        let best_tree = pool_trees[best_ml_idx].clone();
        let final_freqs = split_freqs(0..reps, &best_boot_tree, &pool_trees, &mut pool_splits);
        let sup: BTreeMap<Vec<usize>, f64> = best_tree
            .splits()
            .into_iter()
            .map(|s| {
                (
                    s.clone(),
                    100.0 * final_freqs.get(&s).copied().unwrap_or(0.0),
                )
            })
            .collect();
        let half = reps / 2;
        let corr = if last_corr.is_finite() {
            last_corr
        } else if half > 0 {
            let f1 = split_freqs(0..half, &best_boot_tree, &pool_trees, &mut pool_splits);
            let f2 = split_freqs(half..reps, &best_boot_tree, &pool_trees, &mut pool_splits);
            split_correlation(&f1, &f2)
        } else {
            1.0
        };
        let btrees: Vec<Tree> = best_boot_tree
            .iter()
            .map(|&idx| pool_trees[idx].clone())
            .collect();
        UfbootResult {
            tree: best_tree,
            support: sup,
            boot_trees: btrees,
            pool_size: pool_trees.len(),
            rounds: rounds_done,
            corr,
        }
    }
}

fn newton_1d(start: f64, mut eval: impl FnMut(f64) -> Option<[f64; 3]>) -> Result<(f64, f64), f64> {
    let (mut lo, mut hi) = (1e-7, 10.0);
    let mut x = start.clamp(lo, hi);
    let mut best = (x, f64::NEG_INFINITY);
    for _ in 0..10 {
        let [score, g, h] = eval(x).ok_or(best.0)?;
        if score < best.1 {
            return Err(best.0);
        }
        best = (x, score);
        if (x == lo && g < 0.0) || (x == hi && g > 0.0) {
            return Ok(best);
        }
        if h >= -1e-14 {
            return Err(x);
        }
        if g > 0.0 {
            lo = x;
        } else {
            hi = x;
        }
        let delta = -g / h;
        if delta.abs() < 1e-9 * (1.0 + x) {
            return Ok(best);
        }
        let next = x + delta;
        x = if next <= lo && lo > 1e-7 || next >= hi && hi < 10.0 {
            (lo + hi) * 0.5
        } else {
            next.clamp(lo, hi)
        };
    }
    Err(best.0)
}

/// Write IQ-TREE-compatible `.sitefreq` (1-based site index + 20 AA frequencies).
pub fn write_sitefreq(
    path: &str,
    site_to_pattern: &[usize],
    pattern_freqs: &[[f64; 20]],
) -> io::Result<()> {
    let mut out = io::BufWriter::new(fs::File::create(path)?);
    for (site_idx, &pat_idx) in site_to_pattern.iter().enumerate() {
        write!(out, "{}", site_idx + 1)?;
        for &f in &pattern_freqs[pat_idx] {
            write!(out, "\t{f:.8}")?;
        }
        writeln!(out)?;
    }
    out.flush()
}

/// Read an IQ-TREE-compatible `.sitefreq` file (1-based site index + 20 AA frequencies).
pub fn read_sitefreq(path: &str, expected_sites: usize) -> Result<Vec<[f64; 20]>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("failed to read {path}: {e}"))?;
    let mut freqs = Vec::with_capacity(expected_sites);
    for (line_no, raw) in text.lines().enumerate() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split_whitespace().collect();
        if cols.len() != 21 {
            return Err(format!(
                "{path}:{}: expected 21 columns (site index + 20 AA frequencies), got {}",
                line_no + 1,
                cols.len()
            ));
        }
        let mut f = [0.0_f64; 20];
        let mut sum = 0.0;
        for i in 0..20 {
            let v: f64 = cols[i + 1]
                .parse()
                .map_err(|_| format!("{path}:{}: invalid float '{}'", line_no + 1, cols[i + 1]))?;
            if !v.is_finite() || v < 0.0 {
                return Err(format!("{path}:{}: invalid frequency {v}", line_no + 1));
            }
            f[i] = v.max(1e-6);
            sum += f[i];
        }
        if sum <= 0.0 {
            return Err(format!("{path}:{}: zero frequency row", line_no + 1));
        }
        for v in &mut f {
            *v /= sum;
        }
        freqs.push(f);
    }
    if freqs.len() != expected_sites {
        return Err(format!(
            "{path}: expected {expected_sites} site frequency rows, got {}",
            freqs.len()
        ));
    }
    Ok(freqs)
}

/// Compress `(column_masks, site_freq)` pairs into unique PMSF patterns.
fn patterns_from_sitefreqs(
    a: &Alignment,
    site_freqs: &[[f64; 20]],
) -> (Patterns, Vec<[f64; 20]>, Vec<usize>) {
    let sites = a.rows[0].len();
    let mut map: BTreeMap<(Vec<u32>, [u64; 20]), usize> = BTreeMap::new();
    let mut columns: Vec<(Vec<u32>, usize)> = Vec::new();
    let mut freqs: Vec<[f64; 20]> = Vec::new();
    let mut site_to_pat = Vec::with_capacity(sites);
    for i in 0..sites {
        let col: Vec<u32> = a.rows.iter().map(|r| r[i]).collect();
        let f = site_freqs[i];
        let key = (col.clone(), f.map(f64::to_bits));
        if let Some(&idx) = map.get(&key) {
            columns[idx].1 += 1;
            site_to_pat.push(idx);
        } else {
            let idx = columns.len();
            map.insert(key, idx);
            columns.push((col, 1));
            freqs.push(f);
            site_to_pat.push(idx);
        }
    }
    (
        Patterns {
            columns,
            n: a.names.len(),
        },
        freqs,
        site_to_pat,
    )
}

fn strip_pmsf_modifiers(model: &str) -> (String, String, String) {
    let parts: Vec<&str> = model.split('+').collect();
    let base = parts[0].to_string();
    let mut guide_mods = Vec::new();
    let mut mix_mods = Vec::new();
    for &p in &parts[1..] {
        if p == "PMSF" {
            continue;
        }
        mix_mods.push(p);
        if !matches!(p, "C10" | "C20" | "C60" | "W") {
            guide_mods.push(p);
        }
    }
    let guide_model = if guide_mods.is_empty() {
        base.clone()
    } else {
        format!("{base}+{}", guide_mods.join("+"))
    };
    let mix_model = if mix_mods.is_empty() {
        base.clone()
    } else {
        format!("{base}+{}", mix_mods.join("+"))
    };
    (base, guide_model, mix_model)
}

type RateSpec = (Option<f64>, Option<f64>, Option<Vec<(f64, f64)>>);

fn rate_spec_from_model(model: &str) -> RateSpec {
    let alpha = model.contains("+G4").then_some(1.0);
    let pinv = model.contains("+I").then_some(0.1);
    let freerate = model.split('+').skip(1).find_map(|p| {
        p.strip_prefix('R').and_then(|rest| {
            let k: usize = rest.parse().ok()?;
            let w = 1.0 / k as f64;
            let mut cats: Vec<(f64, f64)> = (0..k)
                .map(|i| (0.2 + 1.6 * i as f64 / (k - 1).max(1) as f64, w))
                .collect();
            normalize_freerate(&mut cats);
            Some(cats)
        })
    });
    (alpha, pinv, freerate)
}

pub fn run(args: &Args, now: Instant) -> Result<(), Box<dyn std::error::Error>> {
    if args.partitions.is_some() || args.datatype.as_deref() == Some("nt") {
        return Err("PMSF requires a single-partition protein (AA) alignment".into());
    }
    if !linked::protein(&args.model) {
        return Err("PMSF requires a protein substitution model (e.g. LG+C20+G4+PMSF)".into());
    }
    let (base_matrix, guide_model, mix_model) = strip_pmsf_modifiers(&args.model);
    if base_matrix == "LGWAG" {
        return Err("PMSF requires a single protein exchangeability matrix (not LGWAG)".into());
    }
    let a = Alignment::read(&fs::read_to_string(&args.input)?, true)?;
    let total_sites = a.rows[0].len();
    if args.nj_only {
        let d = a.patterns(0);
        println!(
            "{}",
            d.start_states(20).newick(&a.names, &Supports::new(), 0)
        );
        return Ok(());
    }

    let prefix = format!("{}.phyrust", args.input);
    let sitefreq_out_path = format!("{prefix}.sitefreq");

    let (patterns, freqs, site_to_pat, guide_tree, init_alpha, init_pinv, init_fr, mix_weights) =
        if let Some(sf_path) = &args.sitefreq {
            let sf = read_sitefreq(sf_path, total_sites)?;
            let (pats, pfreqs, s2p) = patterns_from_sitefreqs(&a, &sf);
            let (al, pi, fr) = rate_spec_from_model(&args.model);
            let start_tree = pats.start_states(20);
            (pats, pfreqs, s2p, start_tree, al, pi, fr, None)
        } else {
            let (pats, s2p) = a.pattern_map();
            let guide = linked::fit_guide_for_pmsf(&pats, &guide_model, &mix_model);
            write_sitefreq(&sitefreq_out_path, &s2p, &guide.freqs)?;
            (
                pats,
                guide.freqs,
                s2p,
                guide.tree,
                guide.alpha,
                guide.pinv,
                guide.freerate,
                guide.mixture_weights,
            )
        };

    let base_block = PmsfBlock::new(
        &base_matrix,
        &patterns,
        &freqs,
        init_alpha,
        init_pinv,
        init_fr,
    );
    let spr = args.search == "SPR";
    let mut starts = vec![guide_tree];
    if args.starts > 1 {
        let extra = patterns.start_states(20).starts(args.starts);
        starts.extend(extra.into_iter().skip(1));
    }

    let runs: Vec<(Tree, PmsfBlock, f64)> = if starts.len() > 1 && rayon::current_num_threads() > 1
    {
        let _scope = PmsfCacheScope::enter(starts.len().min(rayon::current_num_threads()));
        starts
            .into_par_iter()
            .enumerate()
            .map(|(i, t)| base_block.optimize_tree(t, spr, 42 + i as u64, true))
            .collect()
    } else {
        starts
            .into_iter()
            .enumerate()
            .map(|(i, t)| base_block.optimize_tree(t, spr, 42 + i as u64, true))
            .collect()
    };
    let start_scores: Vec<f64> = runs.iter().map(|r| r.2).collect();
    let (mut tree, block, mut score) = runs
        .into_iter()
        .max_by(|a, b| a.2.total_cmp(&b.2))
        .ok_or("no PMSF starts completed")?;
    if !score.is_finite() {
        return Err("non-finite PMSF likelihood".into());
    }

    // Branch support (bootstrap FBP / TBE, UFBoot, SH-aLRT+UFBoot, aBayes, SH-aLRT).
    let mut support_counts = Supports::new();
    let mut float_supports: Option<BTreeMap<Vec<usize>, f64>> = None;
    let mut dual_labels: Option<BTreeMap<Vec<usize>, String>> = None;
    let mut boot_trees_text = String::new();
    let mut support_scale = "percent";
    let mut effective_bootstrap = args.bootstrap;
    let mut ufb_meta: Option<(usize, usize, f64)> = None;

    if args.support == "ufb" || args.support == "sh-alrt+ufb" {
        let ufb_reps = if args.bootstrap > 0 {
            args.bootstrap
        } else {
            1000
        };
        effective_bootstrap = ufb_reps;
        let ufb = block.ufboot(&tree, ufb_reps);
        tree = ufb.tree;
        score = block.score(&tree);
        for bt in &ufb.boot_trees {
            boot_trees_text.push_str(&bt.newick(&a.names, &Supports::new(), 0));
            boot_trees_text.push('\n');
        }
        ufb_meta = Some((ufb.pool_size, ufb.rounds, ufb.corr));
        if args.support == "sh-alrt+ufb" {
            let sh = block.local_branch_supports(&tree, "sh-alrt");
            let labels: BTreeMap<Vec<usize>, String> = ufb
                .support
                .into_iter()
                .map(|(s, u)| {
                    let sh_v = sh.get(&s).copied().unwrap_or(0.0);
                    (s, format!("{sh_v:.1}/{u:.1}"))
                })
                .collect();
            dual_labels = Some(labels);
        } else {
            float_supports = Some(ufb.support);
        }
    } else if args.support == "abayes" || args.support == "sh-alrt" {
        float_supports = Some(block.local_branch_supports(&tree, &args.support));
        if args.support == "abayes" {
            support_scale = "fraction";
        }
    } else if args.bootstrap > 0 && args.support != "none" {
        let m = block.n_sites;
        let boot_runs: Result<Vec<(String, Tree)>, String> = (1..=args.bootstrap)
            .into_par_iter()
            .map(|rep| {
                let mut rng = StdRng::seed_from_u64(rep as u64);
                let mut w_rep = vec![0.0_f64; m];
                for _ in 0..total_sites {
                    let s = rng.gen_range(0..total_sites);
                    w_rep[site_to_pat[s]] += 1.0;
                }
                let rep_block = block.with_weights(w_rep);
                let init_t = tree.clone();
                let (bt, _, bs) = rep_block.optimize_tree(init_t, spr, 1000 + rep as u64, false);
                if !bs.is_finite() {
                    return Err(format!("non-finite PMSF bootstrap replicate {rep}"));
                }
                Ok((bt.newick(&a.names, &Supports::new(), 0), bt))
            })
            .collect();
        let boot_runs = boot_runs?;
        let mut boot_trees = Vec::with_capacity(boot_runs.len());
        for (nwk, bt) in boot_runs {
            boot_trees_text.push_str(&nwk);
            boot_trees_text.push('\n');
            for split in bt.splits() {
                *support_counts.entry(split).or_default() += 1;
            }
            boot_trees.push(bt);
        }
        if args.support == "tbe" {
            float_supports = Some(tbe(&tree, &boot_trees));
        }
    }

    if !boot_trees_text.is_empty() {
        fs::write(format!("{prefix}.boot"), boot_trees_text)?;
    }

    let nwk = if let Some(labels) = &dual_labels {
        tree.newick_labeled(&a.names, labels)
    } else if let Some(fsup) = &float_supports {
        let labels: BTreeMap<Vec<usize>, String> = fsup
            .iter()
            .map(|(k, &v)| {
                let s = if args.support == "abayes" {
                    format!("{v:.4}")
                } else {
                    format!("{v:.2}")
                };
                (k.clone(), s)
            })
            .collect();
        tree.newick_labeled(&a.names, &labels)
    } else {
        tree.newick(
            &a.names,
            &support_counts,
            if args.support == "none" {
                0
            } else {
                args.bootstrap
            },
        )
    };
    fs::write(format!("{prefix}.treefile"), nwk)?;

    let k = (2 * tree.n - 3) + block.rate_param_count();
    let criteria = Criteria::from_count(k, total_sites, score);
    let mut stats = format!(
        "model={}\ndatatype=aa\ntaxa={}\nlnL={score:.10}\npmsf=true\nsitefreq={}\nbootstrap={}\nsupport_method={}\nsupport_scale={support_scale}\nsearch={}\nstarts={}\nstart_lnL={start_scores:?}\ntime={:.3} seconds\n",
        args.model,
        tree.n,
        args.sitefreq.as_deref().unwrap_or(&sitefreq_out_path),
        effective_bootstrap,
        args.support,
        args.search,
        args.starts,
        now.elapsed().as_secs_f64(),
    );
    if let Some((pool_size, rounds, corr)) = ufb_meta {
        writeln!(
            stats,
            "ufboot_trees={pool_size}\nufboot_rounds={rounds}\nufboot_corr={corr:.4}"
        )?;
    }
    writeln!(stats, "k={k}\nAIC={}\nBIC={}", criteria.aic, criteria.bic)?;
    if let Some(v) = criteria.aicc {
        writeln!(stats, "AICc={v}")?;
    }
    if let Some(al) = block.alpha {
        writeln!(stats, "gamma={al}")?;
    }
    if let Some(p) = block.pinv {
        writeln!(stats, "pinv={p}")?;
    }
    if let Some(fr) = &block.freerate {
        let formatted: Vec<String> = fr.iter().map(|(r, w)| format!("{r:.6}:{w:.6}")).collect();
        writeln!(stats, "freerate={}", formatted.join(","))?;
    }
    if let Some(mw) = &mix_weights {
        let formatted: Vec<String> = mw.iter().map(|w| format!("{w:.6}")).collect();
        writeln!(stats, "mixture_weights={}", formatted.join(","))?;
    }
    if !args.no_signals {
        crate::signal::write(&format!("{prefix}.signals.tsv"), &tree, &patterns, &a.names)?;
        let failed =
            linked::write_composition_public(&format!("{prefix}.composition.tsv"), &a, 20)?;
        writeln!(stats, "composition_failed={failed}")?;
    }
    fs::write(format!("{prefix}.stats"), &stats)?;
    print!("{stats}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pmsf_sweep_caches_and_sitefreq_roundtrip_match_fresh_pruning() {
        let a = Alignment::read(
            ">a\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRV\n\
             >b\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRD\n\
             >c\nMKTAYVAKQRQISFVKSNFSRQLEERLGLIEVQVPILSRV\n\
             >d\nMKTAYVAKQRQISFVKSNFSRQLEERLGLIEVQVPILSRD\n\
             >e\nMRTAYVAKQRQITFVKSNFSRQLDERLGLIEVQVPILSRV\n",
            true,
        )
        .unwrap();
        let (pats, s2p) = a.pattern_map();
        let guide = linked::fit_guide_for_pmsf(&pats, "LG+G4", "LG+C20+G4");
        assert_eq!(guide.freqs.len(), pats.columns.len());
        for f in &guide.freqs {
            assert!((f.iter().sum::<f64>() - 1.0).abs() < 1e-10);
        }

        let block = PmsfBlock::new("LG", &pats, &guide.freqs, guide.alpha, None, None);
        let mut t = guide.tree.clone();
        let before = block.score(&t);
        let swept = block.sweep(&mut t);
        let fresh = block.score(&t);
        assert!(
            (swept - fresh).abs() < 1e-8,
            "PMSF cached sweep {swept} vs fresh {fresh}"
        );
        assert!(fresh >= before - 1e-8);

        // Verify trial_caches matches fresh pruning across all NNI moves.
        let base = block.messages(&t);
        for (mut cand, edge) in t.neighbors() {
            let (mut caches, adj) = block.trial_caches(&cand, &t, &base, edge);
            let s = block.optimize_edge(&mut cand, &mut caches, edge, &adj, false);
            let exact = block.score(&cand);
            assert!(
                (s - exact).abs() < 1e-8,
                "PMSF trial_caches mismatch: {s} vs {exact}"
            );
        }

        // Verify .sitefreq write/read round-trip.
        let tmp = std::env::temp_dir().join("phyrust_pmsf_test.sitefreq");
        let tmp_str = tmp.to_str().unwrap();
        write_sitefreq(tmp_str, &s2p, &guide.freqs).unwrap();
        let loaded = read_sitefreq(tmp_str, a.rows[0].len()).unwrap();
        let _ = fs::remove_file(&tmp);
        assert_eq!(loaded.len(), a.rows[0].len());
        let (pats2, freqs2, _) = patterns_from_sitefreqs(&a, &loaded);
        let block2 = PmsfBlock::new("LG", &pats2, &freqs2, guide.alpha, None, None);
        assert!((block2.score(&t) - fresh).abs() < 1e-5);
    }
}
