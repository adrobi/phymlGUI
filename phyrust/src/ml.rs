use crate::{data::Patterns, tree::Tree};
use nalgebra::{Matrix4, Vector4};
use rayon::prelude::*;
type Matrix = Matrix4<f64>;
type Vector = Vector4<f64>;

thread_local! {
    static DNA_SCRATCH: std::cell::RefCell<(Vec<f64>, Vec<f64>, Vec<f64>)> =
        const { std::cell::RefCell::new((Vec::new(), Vec::new(), Vec::new())) };
}

#[derive(Clone)]
pub struct Model {
    pub pi: Vector,
    pub rates: [f64; 6],
    pub alpha: Option<f64>,
    pub pinv: Option<f64>,
    dimensions: usize,
    lambda: Vector,
    left_ev: Matrix,
    right_ev: Matrix,
}
impl Model {
    pub fn new(name: &str, data: &Patterns) -> Self {
        let alpha = name.contains("+G4").then_some(1.);
        let pinv = name.contains("+I").then_some(0.1);
        let name = name.split('+').next().unwrap();
        let mut pi = Vector::repeat(0.25);
        if matches!(name, "HKY85" | "GTR" | "F81" | "TN93") {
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
        let mut model = Self {
            pi,
            alpha,
            pinv,
            rates: [1.; 6],
            dimensions: match name {
                "JC69" | "F81" => 0,
                "TN93" => 2,
                "GTR" => 5,
                _ => 1,
            },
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
        match self.dimensions {
            1 => 1,
            2 => [1, 4][i],
            _ => i,
        }
    }
    fn set(&mut self, i: usize, x: f64) {
        if self.dimensions == 1 {
            self.rates[1] = x;
            self.rates[4] = x;
        } else {
            self.rates[self.rate_index(i)] = x;
        }
        self.decompose();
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
    fn optimize_mixture(&mut self, tree: &Tree, d: &Patterns) {
        if let Some(alpha) = self.alpha {
            self.alpha = Some(maximize(alpha, 0.1, 50., |v| {
                let mut m = self.clone();
                m.alpha = Some(v);
                tree.score(d, &m, d.n)
            }));
        }
        if let Some(p) = self.pinv {
            let score = |v| {
                let mut m = self.clone();
                m.pinv = Some(v);
                tree.score(d, &m, d.n)
            };
            let best = maximize(p.max(1e-6), 1e-6, 0.99, score);
            self.pinv = Some(if score(0.) >= score(best) { 0. } else { best });
        }
    }
}

// Each pattern and rate category needs its own scaling factor until
// probabilities have been mixed. Aggregate log scales would bias +G.
#[derive(Clone)]
struct Profile {
    values: Vec<Vector>,
    scale: Vec<f64>,
}
type Cache = std::collections::HashMap<(usize, usize), Profile>;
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

fn log_mix(logs: &[f64]) -> f64 {
    let peak = logs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !peak.is_finite() {
        return peak;
    }
    peak + logs.iter().map(|x| (x - peak).exp()).sum::<f64>().ln()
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
    fn profile(
        &self,
        u: usize,
        parent: usize,
        d: &Patterns,
        p: &[Matrix],
        cache: &mut Option<Cache>,
    ) -> Profile {
        if let Some(hit) = cache.as_ref().and_then(|c| c.get(&(u, parent))) {
            return hit.clone();
        }
        let mut scale = vec![0.; d.columns.len()];
        if u < self.n {
            let values = d
                .columns
                .iter()
                .map(|(col, _)| Vector::from_fn(|i, _| f64::from(col[u] & (1 << i) != 0)))
                .collect();
            return Profile { values, scale };
        }
        let mut values = vec![Vector::repeat(1.); d.columns.len()];
        for (v, i) in self.children(u, parent) {
            let child = self.profile(v, u, d, p, cache);
            for (j, (x, y)) in values.iter_mut().zip(child.values).enumerate() {
                x.component_mul_assign(&(p[i] * y));
                scale[j] += child.scale[j];
            }
        }
        for (x, s) in values.iter_mut().zip(&mut scale) {
            let norm = x.max();
            if norm > 0. {
                *s += norm.ln();
                *x /= norm;
            }
        }
        let result = Profile { values, scale };
        if let Some(c) = cache {
            c.insert((u, parent), result.clone());
        }
        result
    }
    // A changed edge affects exactly those directed messages whose
    // dependency subtree contains it. Messages pointing back remain valid.
    fn invalidate(&self, node: usize, parent: usize, cache: &mut Cache) {
        for (next, _) in self.children(node, parent) {
            if cache.remove(&(node, next)).is_some() {
                self.invalidate(next, node, cache);
            }
        }
    }
    pub fn score(&self, d: &Patterns, m: &Model, root: usize) -> f64 {
        let classes = self.matrices(m);
        let compute = |c: &Class| {
            let x = self.profile(root, usize::MAX, d, &c.matrices, &mut None);
            x.values
                .iter()
                .enumerate()
                .map(|(j, v)| c.log_weight + x.scale[j] + m.pi.dot(v).ln())
                .collect::<Vec<_>>()
        };
        let per_class: Vec<Vec<f64>> =
            if classes.len() > 1 && d.columns.len() >= 128 && rayon::current_num_threads() > 1 {
                classes.par_iter().map(compute).collect()
            } else {
                classes.iter().map(compute).collect()
            };
        let mut total = 0.;
        for (j, (_, w)) in d.columns.iter().enumerate() {
            let mut row = [f64::NEG_INFINITY; 5];
            for (k, vals) in per_class.iter().enumerate() {
                row[k] = vals[j];
            }
            total += *w as f64 * log_mix(&row);
        }
        total
    }
    fn optimize_edge(&mut self, d: &Patterns, m: &Model, p: &mut [Class], i: usize) -> f64 {
        let [a, b] = self.edges[i].ends;
        let n_sites = d.columns.len();
        let accelerated = p[0].accelerated && !cfg!(feature = "reference");
        let mut max_scale = vec![f64::NEG_INFINITY; n_sites];
        if accelerated {
            let mut var_classes: Vec<(f64, Vec<Vector>, Vec<f64>)> = Vec::with_capacity(p.len());
            let mut inv_probs = vec![0.; n_sites];
            let mut inv_scales = vec![f64::NEG_INFINITY; n_sites];
            for c in p.iter_mut() {
                let left = self.profile(a, b, d, &c.matrices, &mut c.cache);
                let right = self.profile(b, a, d, &c.matrices, &mut c.cache);
                if c.rate == 0. {
                    for j in 0..n_sites {
                        let prob = left.values[j].component_mul(&m.pi).dot(&right.values[j]);
                        if prob > 0. {
                            let s = left.scale[j] + right.scale[j] + c.log_weight;
                            inv_probs[j] = prob;
                            inv_scales[j] = s;
                            max_scale[j] = max_scale[j].max(s);
                        }
                    }
                } else {
                    let mut coeff = Vec::with_capacity(n_sites);
                    let mut scales = Vec::with_capacity(n_sites);
                    for j in 0..n_sites {
                        let s = left.scale[j] + right.scale[j] + c.log_weight;
                        max_scale[j] = max_scale[j].max(s);
                        scales.push(s);
                        coeff.push(
                            (m.right_ev * left.values[j])
                                .component_mul(&(m.right_ev * right.values[j])),
                        );
                    }
                    var_classes.push((c.rate, coeff, scales));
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
            let evaluate = |length: f64| {
                DNA_SCRATCH.with(|cell| {
                    let mut scratch = cell.borrow_mut();
                    let probs = &mut scratch.0;
                    probs.clear();
                    probs.extend_from_slice(&inv_probs);
                    for (rate, coeff, weights) in &var_classes {
                        let exp = m.lambda.map(|l| (l * length * *rate).exp());
                        for j in 0..n_sites {
                            probs[j] += weights[j] * coeff[j].dot(&exp).max(0.);
                        }
                    }
                    probs
                        .iter()
                        .zip(&d.columns)
                        .map(|(prob, (_, w))| *w as f64 * prob.ln())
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
                        let f0 = m.lambda.map(|l| (l * length * *rate).exp());
                        let f1 = f0.component_mul(&m.lambda) * *rate;
                        let f2 = f1.component_mul(&m.lambda) * *rate;
                        for j in 0..n_sites {
                            let c = &coeff[j];
                            let vp = c.dot(&f0);
                            if !(vp > 0. && vp.is_finite()) {
                                return None;
                            }
                            let w = weights[j];
                            probs[j] += w * vp;
                            g_vec[j] += w * c.dot(&f1);
                            h_vec[j] += w * c.dot(&f2);
                        }
                    }
                    let mut out = [0.; 3];
                    for (j, (_, w)) in d.columns.iter().enumerate() {
                        let g = g_vec[j] / probs[j];
                        let weight = *w as f64;
                        out[0] += weight * probs[j].ln();
                        out[1] += weight * g;
                        out[2] += weight * (h_vec[j] / probs[j] - g * g);
                    }
                    out.iter().all(|v| v.is_finite()).then_some(out)
                })
            };
            let length = newton_1d(self.edges[i].length, derivs)
                .map(|(x, _)| x)
                .unwrap_or_else(|start| maximize(start, 1e-7, 10., evaluate));
            self.edges[i].length = length;
            for c in p {
                if let Some(cache) = &mut c.cache {
                    self.invalidate(a, b, cache);
                    self.invalidate(b, a, cache);
                }
                c.matrices[i] = m.transition(length * c.rate);
            }
            return evaluate(length)
                + max_scale
                    .iter()
                    .zip(&d.columns)
                    .map(|(s, (_, w))| s * (*w as f64))
                    .sum::<f64>();
        }
        let mut terms: Vec<_> = p
            .iter_mut()
            .map(|c| {
                let mut left = self.profile(a, b, d, &c.matrices, &mut c.cache);
                let right = self.profile(b, a, d, &c.matrices, &mut c.cache);
                for (j, x) in left.values.iter_mut().enumerate() {
                    x.component_mul_assign(&m.pi);
                    left.scale[j] += right.scale[j] + c.log_weight;
                    // An impossible invariant pattern must not set the scaling reference.
                    if c.rate == 0. && x.dot(&right.values[j]) == 0. {
                        left.scale[j] = f64::NEG_INFINITY
                    }
                    max_scale[j] = max_scale[j].max(left.scale[j]);
                }
                EdgeTerms {
                    rate: c.rate,
                    left: left.values,
                    right: right.values,
                    weights: left.scale,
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
                .zip(&d.columns)
                .map(|(prob, (_, w))| *w as f64 * prob.ln())
                .sum::<f64>()
        };
        let length = maximize(self.edges[i].length, 1e-7, 10., evaluate);
        self.edges[i].length = length;
        for c in p {
            if let Some(cache) = &mut c.cache {
                self.invalidate(a, b, cache);
                self.invalidate(b, a, cache);
            }
            c.matrices[i] = m.transition(length * c.rate);
        }
        evaluate(length)
            + max_scale
                .iter()
                .zip(&d.columns)
                .map(|(s, (_, w))| s * (*w as f64))
                .sum::<f64>()
    }
    fn sweep(&mut self, d: &Patterns, m: &Model) {
        self.sweep_mode(d, m, !cfg!(feature = "reference"))
    }
    pub(crate) fn sweep_mode(&mut self, d: &Patterns, m: &Model, accelerated: bool) {
        let mut p = self.matrices(m);
        self.configure_cache(d, &mut p, accelerated);
        for i in 0..self.edges.len() {
            self.optimize_edge(d, m, &mut p, i);
        }
    }
    fn configure_cache(&self, d: &Patterns, p: &mut [Class], accelerated: bool) {
        // Bound cached vectors for both local refits and full sweeps.
        let bytes = d
            .columns
            .len()
            .saturating_mul(40)
            .saturating_mul(self.edges.len() * 2 * p.len());
        let limit = 256 * 1024 * 1024 / rayon::current_num_threads();
        for class in p {
            class.accelerated = accelerated;
            if accelerated && bytes < limit {
                class.cache = Some(Cache::new());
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
    let starts: Vec<(usize, Tree)> = d.start().starts(count).into_iter().enumerate().collect();
    let runs: Vec<(Tree, Model, f64)> = if starts.len() > 1 && rayon::current_num_threads() > 1 {
        starts
            .into_par_iter()
            .map(|(i, start)| optimize(d, name, start, spr, 42 + i as u64))
            .collect()
    } else {
        starts
            .into_iter()
            .map(|(i, start)| optimize(d, name, start, spr, 42 + i as u64))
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
            if !paired_step(&mut tree, &mut score, &model, d) {
                break;
            }
            // The local changes can shift optimal lengths outside the five subtrees.
            for _ in 0..4 {
                let previous = score;
                tree.sweep(d, &model);
                score = tree.score(d, &model, d.n);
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
            let base = tree.messages(d, &model);
            let mut ranked = Vec::new();
            for e in 0..tree.edges.len() {
                for (i, (mut trial, _)) in tree.around(e).into_iter().enumerate() {
                    let mut matrices = trial.trial_matrices(&tree, &base, e, &model);
                    let value = trial.optimize_edge(d, &model, &mut matrices, e);
                    ranked.push(crate::tree::Nni::new(e, i, trial.edges[e].length, value));
                }
            }
            drop(base);
            let Some(next) = tree.batch_nni(
                ranked,
                32,
                &mut score,
                |trial, e| trial.refit_local(d, &model, e),
                |trial| trial.score(d, &model, d.n),
            ) else {
                break;
            };
            tree = next;
            let mut trial = tree.clone();
            trial.sweep(d, &model);
            let value = trial.score(d, &model, d.n);
            if value.is_finite() && value > score {
                tree = trial;
                score = value;
            }
        }
        if spr && d.n >= 100 {
            let accepted = tree.adaptive_spr(
                &mut score,
                |current, moves| {
                    let base = current.messages(d, &model);
                    moves
                        .iter_mut()
                        .map(|(trial, e)| {
                            let mut matrices = trial.trial_matrices(current, &base, *e, &model);
                            trial.optimize_edge(d, &model, &mut matrices, *e)
                        })
                        .collect()
                },
                |trial, e| {
                    trial.refit_local(d, &model, e);
                },
                |trial| trial.score(d, &model, d.n),
            );
            if accepted > 0 {
                let mut trial = tree.clone();
                trial.sweep(d, &model);
                let value = trial.score(d, &model, d.n);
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
fn optimize(d: &Patterns, name: &str, mut tree: Tree, spr: bool, seed: u64) -> (Tree, Model, f64) {
    use rand::SeedableRng;
    let mut rng = rand::rngs::StdRng::seed_from_u64(seed);
    let mut model = Model::new(name, d);
    let mut score = tree.score(d, &model, d.n);
    let mut need_model_opt = true;
    for pass in 0..12 {
        let previous = score;
        tree.sweep(d, &model);
        if need_model_opt || pass <= 1 {
            for i in 0..model.dimensions {
                let x = model.rates[model.rate_index(i)];
                let mut candidate = model.clone();
                let opt = maximize(x, 0.01, 100., |v| {
                    let mut trial = model.clone();
                    trial.set(i, v);
                    tree.score(d, &trial, d.n)
                });
                candidate.set(i, opt);
                model = candidate;
            }
            model.optimize_mixture(&tree, d);
            need_model_opt = false;
        }
        score = tree.score(d, &model, d.n);
        let moved = improve(&mut tree, &mut score, &model, d, None);
        let mut spr_moved = false;
        if spr && (!moved || pass == 11) {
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
                let better = improve(&mut tree, &mut score, &model, d, Some(moves));
                spr_moved |= better;
                if !radius.advance(better) {
                    // Cross a likelihood valley on a private copy. Never lose the incumbent.
                    use rand::seq::SliceRandom;
                    let choice = tree.neighbors().choose(&mut rng).cloned();
                    if let Some((mut trial, edge)) = choice {
                        let mut local = trial.refit_local(d, &model, edge);
                        for _ in 0..2 {
                            if !improve(&mut trial, &mut local, &model, d, None) {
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
        }
        if moved || spr_moved {
            need_model_opt = true;
        }
        if !moved && !spr_moved && score - previous < 1e-5 {
            break;
        }
        if score - previous < 1e-6 {
            break;
        }
    }
    tree.sweep(d, &model);
    score = tree.score(d, &model, d.n);
    if let (Some(a), Some(p)) = (model.alpha, model.pinv) {
        let mut trial = model.clone();
        let (mut t, x, y, value) = joint_rates(&tree, a, p, score, true, |t, x, y| {
            trial.alpha = Some(x);
            trial.pinv = Some(y);
            t.score(d, &trial, d.n)
        });
        if value > score {
            trial.alpha = Some(x);
            trial.pinv = Some(y);
            t.sweep(d, &trial);
            let final_score = t.score(d, &trial, d.n);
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
    pub(crate) fn refit_local(&mut self, d: &Patterns, m: &Model, edge: usize) -> f64 {
        let [a, b] = self.edges[edge].ends;
        let nearby: Vec<_> = self
            .children(a, b)
            .chain(self.children(b, a))
            .map(|(_, i)| i)
            .collect();
        let mut matrices = self.matrices(m);
        self.configure_cache(d, &mut matrices, !cfg!(feature = "reference"));
        for i in nearby {
            self.optimize_edge(d, m, &mut matrices, i);
        }
        self.optimize_edge(d, m, &mut matrices, edge)
    }
}

impl Tree {
    // All directed profiles of the incumbent, immutable throughout a round.
    fn messages(&self, d: &Patterns, m: &Model) -> Vec<Class> {
        let mut p = self.matrices(m);
        self.configure_cache(d, &mut p, !cfg!(feature = "reference"));
        for c in &mut p {
            if c.cache.is_none() {
                continue;
            }
            for e in &self.edges {
                let [a, b] = e.ends;
                for (u, v) in [(a, b), (b, a)] {
                    if u >= self.n && !c.cache.as_ref().unwrap().contains_key(&(u, v)) {
                        self.profile(u, v, d, &c.matrices, &mut c.cache);
                    }
                }
            }
        }
        p
    }

    // Mark the paths from changed endpoints back to the scoring edge.
    // Outside those paths the directed subtrees and their lengths are identical.
    fn trial_matrices(&self, old: &Tree, base: &[Class], edge: usize, m: &Model) -> Vec<Class> {
        let mut dirty = vec![false; 2 * self.n - 2];
        let mut adj = vec![Vec::new(); dirty.len()];
        let mut changed = vec![];
        for (i, (a, b)) in self.edges.iter().zip(&old.edges).enumerate() {
            let [u, v] = a.ends;
            adj[u].push(v);
            adj[v].push(u);
            if a.ends != b.ends || a.length != b.length {
                for x in a.ends.into_iter().chain(b.ends) {
                    dirty[x] = true;
                }
                changed.push(i);
            }
        }
        fn mark(u: usize, parent: usize, adj: &[Vec<usize>], dirty: &mut [bool]) {
            for &v in &adj[u] {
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
        base.iter()
            .map(|c| {
                let mut matrices = c.matrices.clone();
                for &i in &changed {
                    if self.edges[i].length != old.edges[i].length {
                        matrices[i] = m.transition(self.edges[i].length * c.rate);
                    }
                }
                let cache = c.cache.as_ref().map(|source| {
                    let mut local = Cache::new();
                    for u in self.n..dirty.len() {
                        if dirty[u] {
                            continue;
                        }
                        for &v in &adj[u] {
                            if dirty[v] {
                                local.insert((u, v), source[&(u, v)].clone());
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
            .collect()
    }
}

fn paired_step(tree: &mut Tree, score: &mut f64, m: &Model, d: &Patterns) -> bool {
    let base = tree.messages(d, m);
    let mut ranked: Vec<_> = tree
        .paired()
        .into_par_iter()
        .map(|(mut t, i, j, boundary)| {
            let mut p = t.trial_matrices(tree, &base, i, m);
            t.optimize_edge(d, m, &mut p, i);
            let s = t.optimize_edge(d, m, &mut p, j);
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
            let mut p = t.trial_matrices(tree, &base, i, m);
            for _ in 0..2 {
                for e in boundary.into_iter().chain([i, j]) {
                    s = t.optimize_edge(d, m, &mut p, e);
                }
            }
            (t, j, s)
        })
        .collect();
    choose(tree, score, m, d, trials)
}

fn improve(
    tree: &mut Tree,
    score: &mut f64,
    m: &Model,
    d: &Patterns,
    moves: Option<Vec<(Tree, usize)>>,
) -> bool {
    let moves = moves.unwrap_or_else(|| tree.neighbors());
    let base = tree.messages(d, m);
    let ranked: Vec<_> = moves
        .into_par_iter()
        .map(|(mut t, edge)| {
            let mut p = t.trial_matrices(tree, &base, edge, m);
            let s = t.optimize_edge(d, m, &mut p, edge);
            (t, edge, s)
        })
        .collect();
    choose(tree, score, m, d, ranked)
}

fn choose(
    tree: &mut Tree,
    score: &mut f64,
    m: &Model,
    d: &Patterns,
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
            let s = t.refit_local(d, m, e);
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
    let t = d.start();
    let mut moves = t.neighbors();
    moves.extend(t.spr_band(2, 5, 50, &mut rand::rngs::StdRng::seed_from_u64(7)));
    moves.extend(t.paired().into_iter().map(|(x, i, _, _)| (x, i)));
    for name in ["JC69", "TN93+I+G4"] {
        let m = Model::new(name, &d);
        let base = t.messages(&d, &m);
        for (mut trial, i) in moves.clone() {
            let mut p = trial.trial_matrices(&t, &base, i, &m);
            let s = trial.optimize_edge(&d, &m, &mut p, i);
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
