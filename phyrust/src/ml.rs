use crate::{data::Patterns, tree::Tree};
use nalgebra::{Matrix4, Vector4};
use rayon::prelude::*;
type Matrix = Matrix4<f64>;
type Vector = Vector4<f64>;

#[derive(Clone)]
pub struct Model {
    pub pi: Vector,
    pub rates: [f64; 6],
    pub alpha: Option<f64>,
    pub pinv: Option<f64>,
    dimensions: usize,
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
        Self {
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
        }
    }
    pub fn transition(&self, t: f64) -> Matrix {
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
        (q * (t / scale)).exp()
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
        let mut logs = vec![[f64::NEG_INFINITY; 5]; d.columns.len()];
        for (k, c) in self.matrices(m).iter().enumerate() {
            let x = self.profile(root, usize::MAX, d, &c.matrices, &mut None);
            for (j, v) in x.values.iter().enumerate() {
                logs[j][k] = c.log_weight + x.scale[j] + m.pi.dot(v).ln();
            }
        }
        logs.iter()
            .zip(&d.columns)
            .map(|(row, (_, w))| *w as f64 * log_mix(row))
            .sum()
    }
    fn optimize_edge(&mut self, d: &Patterns, m: &Model, p: &mut [Class], i: usize) -> f64 {
        let [a, b] = self.edges[i].ends;
        let mut max_scale = vec![f64::NEG_INFINITY; d.columns.len()];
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
        let accelerated = p[0].accelerated;
        let evaluate = |length| {
            let mut probs = vec![0.; d.columns.len()];
            for term in &terms {
                let mat = m.transition(length * term.rate);
                accumulate(term, &mat, &mut probs, accelerated);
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

// Golden-section search on log coordinates, retaining the incumbent on ties.
pub(crate) fn maximize(x: f64, min: f64, max: f64, mut f: impl FnMut(f64) -> f64) -> f64 {
    let (mut lo, mut hi) = (min.ln(), max.ln());
    let mut best = (x, f(x));
    let mut eval = |z: f64| {
        let v = f(z.exp());
        if v > best.1 {
            best = (z.exp(), v)
        }
        v
    };
    let ratio = 0.6180339887498949;
    let mut a = hi - ratio * (hi - lo);
    let mut b = lo + ratio * (hi - lo);
    let (mut fa, mut fb) = (eval(a), eval(b));
    for _ in 0..24 {
        if fa < fb {
            lo = a;
            a = b;
            fa = fb;
            b = lo + ratio * (hi - lo);
            fb = eval(b);
        } else {
            hi = b;
            b = a;
            fb = fa;
            a = hi - ratio * (hi - lo);
            fa = eval(a);
        }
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
    let mut scores = Vec::new();
    let mut best = None;
    for (i, start) in d.start().starts(count).into_iter().enumerate() {
        let run = optimize(d, name, start, spr, 42 + i as u64);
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
            for _ in 0..10 {
                let previous = score;
                tree.sweep(d, &model);
                score = tree.score(d, &model, d.n);
                if score - previous < 1e-7 {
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
    for pass in 0..12 {
        let previous = score;
        tree.sweep(d, &model);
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
        score = tree.score(d, &model, d.n);
        let moved = improve(&mut tree, &mut score, &model, d, None);
        if spr && (!moved || pass == 11) {
            let mut radius = Radius::default();
            // Limit successful resets as well as unsuccessful expansions.
            for _ in 0..6 {
                let (lo, hi) = radius.band();
                let limit = if d.n < 80 { 512 } else { 96 };
                let moves = tree.spr_band(lo, hi, limit, &mut rng);
                let better = improve(&mut tree, &mut score, &model, d, Some(moves));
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
                        }
                    }
                    break;
                }
            }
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
    ranked.truncate(256);
    let trials = ranked
        .into_par_iter()
        .map(|(mut t, i, j, boundary, mut s)| {
            let mut p = t.trial_matrices(tree, &base, i, m);
            for _ in 0..3 {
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
    ranked.truncate(8);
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
