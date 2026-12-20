//! Non-reversible 12-parameter DNA substitution model (UNREST; Yang, 1994)
//! with outgroup-free Maximum Likelihood rooting across all 2n - 3 edges.
use crate::{
    data::{Alignment, Patterns},
    ml::{gamma_means, maximize, search},
    selection::Criteria,
    tree::{Supports, Tree},
    Args,
};
use nalgebra::{Matrix4, Vector4};
use rayon::prelude::*;
use std::{fmt::Write as FmtWrite, fs, io::Write as IoWrite, time::Instant};

type Mat4 = Matrix4<f64>;
type Vec4 = Vector4<f64>;

/// The 12 directed off-diagonal pairs `(from, to)` for DNA states `A=0, C=1, G=2, T=3`.
/// Entry 11 (`T -> G`) is fixed to 1.0 as the rate-scale reference; entries 0..11 are free.
pub const PAIRS: [(usize, usize); 12] = [
    (0, 1),
    (0, 2),
    (0, 3),
    (1, 0),
    (1, 2),
    (1, 3),
    (2, 0),
    (2, 1),
    (2, 3),
    (3, 0),
    (3, 1),
    (3, 2),
];

#[derive(Clone)]
pub struct UnrestModel {
    pub rates: [f64; 12],
    pub pi: Vec4,
    pub q_norm: Mat4,
    pub alpha: Option<f64>,
    pub pinv: Option<f64>,
}

impl UnrestModel {
    pub fn from_rates(mut rates: [f64; 12], alpha: Option<f64>, pinv: Option<f64>) -> Self {
        for r in &mut rates {
            *r = r.clamp(1e-6, 1e6);
        }
        rates[11] = 1.0;
        let mut model = Self {
            rates,
            pi: Vec4::repeat(0.25),
            q_norm: Mat4::zeros(),
            alpha,
            pinv,
        };
        model.rebuild();
        model
    }

    /// Initialize UNREST directly from a fitted reversible GTR model so
    /// the starting likelihood is guaranteed to match or exceed GTR.
    pub fn from_reversible(gtr: &crate::ml::Model) -> Self {
        // Reversible lower-triangle pairs: AC, AG, AT, CG, CT, GT.
        let sym = [
            ((0, 1), gtr.rates[0]),
            ((0, 2), gtr.rates[1]),
            ((0, 3), gtr.rates[2]),
            ((1, 2), gtr.rates[3]),
            ((1, 3), gtr.rates[4]),
            ((2, 3), gtr.rates[5]),
        ];
        let mut mat = Mat4::zeros();
        for ((i, j), r) in sym {
            mat[(i, j)] = r * gtr.pi[j];
            mat[(j, i)] = r * gtr.pi[i];
        }
        let denom = mat[(3, 2)].max(1e-6);
        let mut rates = [1.0; 12];
        for (k, &(i, j)) in PAIRS.iter().enumerate() {
            rates[k] = (mat[(i, j)] / denom).clamp(1e-6, 1e6);
        }
        rates[11] = 1.0;
        Self::from_rates(rates, gtr.alpha, gtr.pinv)
    }

    pub fn rebuild(&mut self) {
        let mut q = Mat4::zeros();
        for (k, &(i, j)) in PAIRS.iter().enumerate() {
            q[(i, j)] = self.rates[k];
        }
        for i in 0..4 {
            let off: f64 = (0..4).filter(|&j| j != i).map(|j| q[(i, j)]).sum();
            q[(i, i)] = -off;
        }
        // Solve pi^T Q = 0, sum(pi) = 1.
        let mut a = q.transpose();
        for j in 0..4 {
            a[(3, j)] = 1.0;
        }
        let rhs = Vec4::new(0.0, 0.0, 0.0, 1.0);
        let mut pi = a.lu().solve(&rhs).unwrap_or_else(|| Vec4::repeat(0.25));
        for v in pi.iter_mut() {
            *v = v.max(1e-12);
        }
        pi /= pi.sum();
        let scale = -pi.dot(&q.diagonal());
        self.pi = pi;
        self.q_norm = if scale > 0.0 && scale.is_finite() {
            q / scale
        } else {
            q
        };
    }

    /// Directed transition probability matrix `P(t) = exp(Q_norm * t)`,
    /// where `P[(i, j)] = Pr(child = j | parent = i, length = t)`.
    pub fn transition(&self, t: f64) -> Mat4 {
        let mut p = (self.q_norm * t).exp();
        for i in 0..4 {
            let mut row_sum = 0.0;
            for j in 0..4 {
                let v = p[(i, j)].max(0.0);
                p[(i, j)] = v;
                row_sum += v;
            }
            if row_sum > 0.0 {
                for j in 0..4 {
                    p[(i, j)] /= row_sum;
                }
            }
        }
        p
    }

    fn rate_classes(&self) -> Vec<(f64, f64)> {
        let pinv = self.pinv.unwrap_or(0.0);
        let var = 1.0 - pinv;
        if let Some(a) = self.alpha {
            let means = gamma_means(a);
            let w = var / 4.0;
            means.into_iter().map(|r| (r / var, w)).collect()
        } else {
            vec![(1.0 / var, var)]
        }
    }
}

struct UnrestData {
    // Row-major by taxon: rows[taxon * n_sites + j] in 0..16
    rows: Vec<u8>,
    weights: Vec<f64>,
    shared_mask: Vec<u8>,
    n_sites: usize,
}

impl UnrestData {
    fn from_patterns(data: &Patterns) -> Self {
        let n_sites = data.columns.len();
        let mut rows = vec![0u8; data.n * n_sites];
        let mut weights = Vec::with_capacity(n_sites);
        let mut shared_mask = Vec::with_capacity(n_sites);
        for (j, (col, w)) in data.columns.iter().enumerate() {
            weights.push(*w as f64);
            let mut shared = 15u8;
            for (t, &mask) in col.iter().enumerate() {
                let m = (mask & 15) as u8;
                rows[t * n_sites + j] = m;
                shared &= m;
            }
            shared_mask.push(shared);
        }
        Self {
            rows,
            weights,
            shared_mask,
            n_sites,
        }
    }

    #[inline]
    fn row(&self, taxon: usize) -> &[u8] {
        let start = taxon * self.n_sites;
        &self.rows[start..start + self.n_sites]
    }

    fn inv_logs(&self, model: &UnrestModel) -> Vec<f64> {
        let pinv = model.pinv.unwrap_or(0.0);
        if pinv <= 0.0 {
            return vec![f64::NEG_INFINITY; self.n_sites];
        }
        self.shared_mask
            .iter()
            .map(|&shared| {
                let mut p_inv = 0.0;
                for i in 0..4 {
                    if shared & (1 << i) != 0 {
                        p_inv += model.pi[i];
                    }
                }
                if p_inv > 0.0 {
                    (pinv * p_inv).ln()
                } else {
                    f64::NEG_INFINITY
                }
            })
            .collect()
    }
}

#[inline]
fn leaf_lut(mat: &Mat4) -> [Vec4; 16] {
    let c0 = mat.column(0).into_owned();
    let c1 = mat.column(1).into_owned();
    let c2 = mat.column(2).into_owned();
    let c3 = mat.column(3).into_owned();
    std::array::from_fn(|mask| {
        let mut v = Vec4::zeros();
        if mask & 1 != 0 {
            v += c0;
        }
        if mask & 2 != 0 {
            v += c1;
        }
        if mask & 4 != 0 {
            v += c2;
        }
        if mask & 8 != 0 {
            v += c3;
        }
        v
    })
}

#[derive(Clone)]
struct UnrestPartial {
    values: Vec<Vec4>,
    scale: Vec<f64>,
}

fn adjacency(t: &Tree) -> Vec<[(usize, usize); 3]> {
    let mut links = vec![[(usize::MAX, 0); 3]; t.n - 2];
    for (i, e) in t.edges.iter().enumerate() {
        let [a, b] = e.ends;
        for (u, v) in [(a, b), (b, a)] {
            if u >= t.n {
                *links[u - t.n]
                    .iter_mut()
                    .find(|x| x.0 == usize::MAX)
                    .unwrap() = (v, i);
            }
        }
    }
    links
}

/// Combine two child-side messages projected by `p1` and `p2` into a rescaled parent partial.
#[allow(clippy::too_many_arguments)]
fn combine_two(
    ud: &UnrestData,
    n: usize,
    v1: usize,
    p1: &Mat4,
    m1: Option<&UnrestPartial>,
    v2: usize,
    p2: &Mat4,
    m2: Option<&UnrestPartial>,
) -> UnrestPartial {
    let m = ud.n_sites;
    let mut values = Vec::with_capacity(m);
    let mut scale = Vec::with_capacity(m);
    if v1 < n && v2 < n {
        let lut1 = leaf_lut(p1);
        let lut2 = leaf_lut(p2);
        let r1 = ud.row(v1);
        let r2 = ud.row(v2);
        for (&b1, &b2) in r1.iter().zip(r2) {
            let mut x = lut1[b1 as usize].component_mul(&lut2[b2 as usize]);
            let mx = x.max();
            if mx > 0.0 {
                x /= mx;
                scale.push(mx.ln());
            } else {
                scale.push(0.0);
            }
            values.push(x);
        }
    } else if v1 < n || v2 < n {
        let (vl, pl, pi, mi) = if v1 < n {
            (v1, p1, p2, m2.unwrap())
        } else {
            (v2, p2, p1, m1.unwrap())
        };
        let lut = leaf_lut(pl);
        let rl = ud.row(vl);
        for (&bl, (y, &sc)) in rl.iter().zip(mi.values.iter().zip(&mi.scale)) {
            let mut x = lut[bl as usize].component_mul(&(pi * y));
            let mx = x.max();
            if mx > 0.0 {
                x /= mx;
                scale.push(sc + mx.ln());
            } else {
                scale.push(sc);
            }
            values.push(x);
        }
    } else {
        let c1 = m1.unwrap();
        let c2 = m2.unwrap();
        for j in 0..m {
            let mut x = (p1 * c1.values[j]).component_mul(&(p2 * c2.values[j]));
            let mut sc = c1.scale[j] + c2.scale[j];
            let mx = x.max();
            if mx > 0.0 {
                x /= mx;
                sc += mx.ln();
            }
            values.push(x);
            scale.push(sc);
        }
    }
    UnrestPartial { values, scale }
}

fn prune_directed_fast(
    tree: &Tree,
    links: &[[(usize, usize); 3]],
    ud: &UnrestData,
    mats: &[Mat4],
    u: usize,
    parent: usize,
) -> Option<UnrestPartial> {
    if u < tree.n {
        return None;
    }
    let mut kids = [(0usize, 0usize); 2];
    let mut count = 0usize;
    for &(v, e) in &links[u - tree.n] {
        if v != parent {
            kids[count] = (v, e);
            count += 1;
        }
    }
    let [(v1, e1), (v2, e2)] = kids;
    let m1 = prune_directed_fast(tree, links, ud, mats, v1, u);
    let m2 = prune_directed_fast(tree, links, ud, mats, v2, u);
    Some(combine_two(
        ud,
        tree.n,
        v1,
        &mats[e1],
        m1.as_ref(),
        v2,
        &mats[e2],
        m2.as_ref(),
    ))
}

fn mix_class_logs(ud: &UnrestData, inv_logs: &[f64], class_logs: &[Vec<f64>]) -> f64 {
    let mut total = 0.0;
    for (j, (&w, &inv_log)) in ud.weights.iter().zip(inv_logs).enumerate() {
        let mx = class_logs.iter().fold(inv_log, |acc, v| acc.max(v[j]));
        if !mx.is_finite() {
            return mx;
        }
        let mut sum = (inv_log - mx).exp();
        for v in class_logs {
            sum += (v[j] - mx).exp();
        }
        total += w * (mx + sum.ln());
    }
    total
}

/// Score a root placed between nodes `a` and `b` at branch lengths `len_a`, `len_b`
/// directly from precomputed directional partials `(la, lb)` per rate class (`O(1)` in taxa).
#[allow(clippy::too_many_arguments)]
fn score_split_from_partials(
    ud: &UnrestData,
    inv_logs: &[f64],
    model: &UnrestModel,
    classes: &[(f64, f64)],
    a: usize,
    b: usize,
    partials_a: &[Option<&UnrestPartial>],
    partials_b: &[Option<&UnrestPartial>],
    len_a: f64,
    len_b: f64,
) -> f64 {
    let m = ud.n_sites;
    let mut class_logs: Vec<Vec<f64>> = Vec::with_capacity(classes.len());
    for (k, &(rate, weight)) in classes.iter().enumerate() {
        let log_w = weight.ln();
        let pa = model.transition(len_a * rate);
        let pb = model.transition(len_b * rate);
        let mut logs = Vec::with_capacity(m);
        match (partials_a[k], partials_b[k]) {
            (Some(la), Some(lb)) => {
                for j in 0..m {
                    let root_vec = (pa * la.values[j]).component_mul(&(pb * lb.values[j]));
                    let prob = model.pi.dot(&root_vec);
                    logs.push(log_w + la.scale[j] + lb.scale[j] + prob.max(0.0).ln());
                }
            }
            (None, Some(lb)) => {
                let luta = leaf_lut(&pa);
                let ra = ud.row(a);
                for j in 0..m {
                    let root_vec = luta[ra[j] as usize].component_mul(&(pb * lb.values[j]));
                    let prob = model.pi.dot(&root_vec);
                    logs.push(log_w + lb.scale[j] + prob.max(0.0).ln());
                }
            }
            (Some(la), None) => {
                let lutb = leaf_lut(&pb);
                let rb = ud.row(b);
                for j in 0..m {
                    let root_vec = (pa * la.values[j]).component_mul(&lutb[rb[j] as usize]);
                    let prob = model.pi.dot(&root_vec);
                    logs.push(log_w + la.scale[j] + prob.max(0.0).ln());
                }
            }
            (None, None) => {
                let luta = leaf_lut(&pa);
                let lutb = leaf_lut(&pb);
                let ra = ud.row(a);
                let rb = ud.row(b);
                for j in 0..m {
                    let root_vec = luta[ra[j] as usize].component_mul(&lutb[rb[j] as usize]);
                    let prob = model.pi.dot(&root_vec);
                    logs.push(log_w + prob.max(0.0).ln());
                }
            }
        }
        class_logs.push(logs);
    }
    mix_class_logs(ud, inv_logs, &class_logs)
}

#[cfg(test)]
fn tip_partials(data: &Patterns, tip: usize) -> Vec<Vec4> {
    data.columns
        .iter()
        .map(|(col, _)| {
            let mask = col[tip];
            Vec4::from_fn(|i, _| f64::from(mask & (1 << i) != 0))
        })
        .collect()
}

#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn prune_directed_ref(
    tree: &Tree,
    links: &[[(usize, usize); 3]],
    data: &Patterns,
    model: &UnrestModel,
    rate: f64,
    u: usize,
    parent: usize,
    scale: &mut [f64],
) -> Vec<Vec4> {
    if u < tree.n {
        return tip_partials(data, u);
    }
    let m = data.columns.len();
    let mut acc = vec![Vec4::repeat(1.0); m];
    for &(v, edge_idx) in &links[u - tree.n] {
        if v == parent {
            continue;
        }
        let child = prune_directed_ref(tree, links, data, model, rate, v, u, scale);
        let p = model.transition(tree.edges[edge_idx].length * rate);
        for (dst, src) in acc.iter_mut().zip(&child) {
            let proj = p * src;
            dst.component_mul_assign(&proj);
        }
    }
    for (v, s) in acc.iter_mut().zip(scale.iter_mut()) {
        let mx = v.max();
        if mx > 0.0 {
            *v /= mx;
            *s += mx.ln();
        }
    }
    acc
}

/// Exact brute-force directed rooted log-likelihood placing the root on `edge_idx = (a, b)`
/// at fraction `pos` from `a` (`len_a = pos * L`, `len_b = (1 - pos) * L`).
#[cfg(test)]
pub fn score_rooted(
    tree: &Tree,
    data: &Patterns,
    model: &UnrestModel,
    edge_idx: usize,
    pos: f64,
) -> f64 {
    let links = adjacency(tree);
    let [a, b] = tree.edges[edge_idx].ends;
    let total_len = tree.edges[edge_idx].length;
    let len_a = (total_len * pos).clamp(0.0, 10.0);
    let len_b = (total_len * (1.0 - pos)).clamp(0.0, 10.0);
    let m = data.columns.len();
    let classes = model.rate_classes();
    let pinv = model.pinv.unwrap_or(0.0);
    let mut class_logs: Vec<Vec<f64>> = Vec::with_capacity(classes.len());
    for &(rate, weight) in &classes {
        let mut scale = vec![weight.ln(); m];
        let la = prune_directed_ref(tree, &links, data, model, rate, a, b, &mut scale);
        let lb = prune_directed_ref(tree, &links, data, model, rate, b, a, &mut scale);
        let pa = model.transition(len_a * rate);
        let pb = model.transition(len_b * rate);
        let mut logs = Vec::with_capacity(m);
        for ((va, vb), s) in la.iter().zip(&lb).zip(scale) {
            let root_vec = (pa * va).component_mul(&(pb * vb));
            let prob = model.pi.dot(&root_vec);
            logs.push(s + prob.max(0.0).ln());
        }
        class_logs.push(logs);
    }
    let mut total = 0.0;
    for (j, (col, w)) in data.columns.iter().enumerate() {
        let inv_log = if pinv > 0.0 {
            let shared = col.iter().fold(u32::MAX, |acc, &mask| acc & mask);
            let p_inv: f64 = (0..4)
                .filter(|&i| shared & (1 << i) != 0)
                .map(|i| model.pi[i])
                .sum();
            if p_inv > 0.0 {
                (pinv * p_inv).ln()
            } else {
                f64::NEG_INFINITY
            }
        } else {
            f64::NEG_INFINITY
        };
        let mx = class_logs.iter().fold(inv_log, |acc, v| acc.max(v[j]));
        if !mx.is_finite() {
            return mx;
        }
        let mut sum = (inv_log - mx).exp();
        for v in &class_logs {
            sum += (v[j] - mx).exp();
        }
        total += (*w as f64) * (mx + sum.ln());
    }
    total
}

fn score_rooted_fast(
    tree: &Tree,
    links: &[[(usize, usize); 3]],
    ud: &UnrestData,
    model: &UnrestModel,
    edge_idx: usize,
    pos: f64,
) -> f64 {
    let [a, b] = tree.edges[edge_idx].ends;
    let total_len = tree.edges[edge_idx].length;
    let len_a = (total_len * pos).clamp(0.0, 10.0);
    let len_b = (total_len * (1.0 - pos)).clamp(0.0, 10.0);
    let classes = model.rate_classes();
    let inv_logs = ud.inv_logs(model);
    let eval_class = |&(rate, weight): &(f64, f64)| -> Vec<f64> {
        let mats: Vec<Mat4> = tree
            .edges
            .iter()
            .map(|e| model.transition(e.length * rate))
            .collect();
        let la = prune_directed_fast(tree, links, ud, &mats, a, b);
        let lb = prune_directed_fast(tree, links, ud, &mats, b, a);
        let pa = model.transition(len_a * rate);
        let pb = model.transition(len_b * rate);
        let log_w = weight.ln();
        let m = ud.n_sites;
        let mut logs = Vec::with_capacity(m);
        match (la.as_ref(), lb.as_ref()) {
            (Some(la), Some(lb)) => {
                for j in 0..m {
                    let root_vec = (pa * la.values[j]).component_mul(&(pb * lb.values[j]));
                    logs.push(
                        log_w + la.scale[j] + lb.scale[j] + model.pi.dot(&root_vec).max(0.0).ln(),
                    );
                }
            }
            (None, Some(lb)) => {
                let luta = leaf_lut(&pa);
                let ra = ud.row(a);
                for j in 0..m {
                    let root_vec = luta[ra[j] as usize].component_mul(&(pb * lb.values[j]));
                    logs.push(log_w + lb.scale[j] + model.pi.dot(&root_vec).max(0.0).ln());
                }
            }
            (Some(la), None) => {
                let lutb = leaf_lut(&pb);
                let rb = ud.row(b);
                for j in 0..m {
                    let root_vec = (pa * la.values[j]).component_mul(&lutb[rb[j] as usize]);
                    logs.push(log_w + la.scale[j] + model.pi.dot(&root_vec).max(0.0).ln());
                }
            }
            (None, None) => {
                let luta = leaf_lut(&pa);
                let lutb = leaf_lut(&pb);
                let ra = ud.row(a);
                let rb = ud.row(b);
                for j in 0..m {
                    let root_vec = luta[ra[j] as usize].component_mul(&lutb[rb[j] as usize]);
                    logs.push(log_w + model.pi.dot(&root_vec).max(0.0).ln());
                }
            }
        }
        logs
    };
    let class_logs: Vec<Vec<f64>> =
        if classes.len() > 1 && ud.n_sites >= 128 && rayon::current_num_threads() > 1 {
            classes.par_iter().map(eval_class).collect()
        } else {
            classes.iter().map(eval_class).collect()
        };
    mix_class_logs(ud, &inv_logs, &class_logs)
}

/// Compute all `2 * edges.len()` directed away-from-parent partials for every rate class
/// in strictly `O(n)` via a postorder (down-to-root) pass followed by a preorder (root-to-leaves) pass.
/// Slot `2 * e + 0` holds the partial at `edges[e].ends[0]` pointing away from `ends[1]`,
/// and slot `2 * e + 1` holds the partial at `edges[e].ends[1]` pointing away from `ends[0]`.
fn all_directed_partials(
    tree: &Tree,
    links: &[[(usize, usize); 3]],
    ud: &UnrestData,
    model: &UnrestModel,
    classes: &[(f64, f64)],
) -> Vec<Vec<Option<UnrestPartial>>> {
    let build_class = |&(rate, _): &(f64, f64)| -> Vec<Option<UnrestPartial>> {
        let mats: Vec<Mat4> = tree
            .edges
            .iter()
            .map(|e| model.transition(e.length * rate))
            .collect();
        let mut msgs: Vec<Option<UnrestPartial>> = vec![None; tree.edges.len() * 2];

        // Pass 1 (postorder): compute partial[c <- p] for every edge (p, c) away from root = tree.n.
        #[allow(clippy::too_many_arguments)]
        fn postorder(
            tree: &Tree,
            links: &[[(usize, usize); 3]],
            ud: &UnrestData,
            mats: &[Mat4],
            msgs: &mut [Option<UnrestPartial>],
            u: usize,
            parent: usize,
            parent_edge: usize,
        ) {
            if u < tree.n {
                return;
            }
            let mut kids = [(0usize, 0usize); 3];
            let mut count = 0usize;
            for &(v, e) in &links[u - tree.n] {
                if v != parent {
                    kids[count] = (v, e);
                    count += 1;
                }
            }
            for &(v, e) in &kids[..count] {
                postorder(tree, links, ud, mats, msgs, v, u, e);
            }
            if parent != usize::MAX {
                let [(v1, e1), (v2, e2)] = [kids[0], kids[1]];
                let s1 = 2 * e1 + usize::from(tree.edges[e1].ends[1] == v1);
                let s2 = 2 * e2 + usize::from(tree.edges[e2].ends[1] == v2);
                let p = combine_two(
                    ud,
                    tree.n,
                    v1,
                    &mats[e1],
                    msgs[s1].as_ref(),
                    v2,
                    &mats[e2],
                    msgs[s2].as_ref(),
                );
                let dst = 2 * parent_edge + usize::from(tree.edges[parent_edge].ends[1] == u);
                msgs[dst] = Some(p);
            }
        }

        // Pass 2 (preorder): compute partial[u <- c] for every child c of u.
        fn preorder(
            tree: &Tree,
            links: &[[(usize, usize); 3]],
            ud: &UnrestData,
            mats: &[Mat4],
            msgs: &mut [Option<UnrestPartial>],
            u: usize,
            parent: usize,
        ) {
            if u < tree.n {
                return;
            }
            let nbrs = links[u - tree.n];
            for idx in 0..3 {
                let (c, ec) = nbrs[idx];
                if c == parent {
                    continue;
                }
                let (v1, e1) = nbrs[(idx + 1) % 3];
                let (v2, e2) = nbrs[(idx + 2) % 3];
                let s1 = 2 * e1 + usize::from(tree.edges[e1].ends[1] == v1);
                let s2 = 2 * e2 + usize::from(tree.edges[e2].ends[1] == v2);
                let p = combine_two(
                    ud,
                    tree.n,
                    v1,
                    &mats[e1],
                    msgs[s1].as_ref(),
                    v2,
                    &mats[e2],
                    msgs[s2].as_ref(),
                );
                let dst = 2 * ec + usize::from(tree.edges[ec].ends[1] == u);
                msgs[dst] = Some(p);
                preorder(tree, links, ud, mats, msgs, c, u);
            }
        }

        let root = tree.n;
        postorder(tree, links, ud, &mats, &mut msgs, root, usize::MAX, 0);
        preorder(tree, links, ud, &mats, &mut msgs, root, usize::MAX);
        msgs
    };
    if classes.len() > 1 && ud.n_sites >= 128 && rayon::current_num_threads() > 1 {
        classes.par_iter().map(build_class).collect()
    } else {
        classes.iter().map(build_class).collect()
    }
}

fn optimize_model(
    tree: &Tree,
    links: &[[(usize, usize); 3]],
    ud: &UnrestData,
    model: &mut UnrestModel,
    root_edge: usize,
    pos: f64,
) {
    for k in 0..11 {
        let cur = model.rates[k];
        let best = maximize(cur, 1e-3, 50.0, |v| {
            model.rates[k] = v;
            model.rebuild();
            score_rooted_fast(tree, links, ud, model, root_edge, pos)
        });
        model.rates[k] = best;
        model.rebuild();
    }
    if let Some(a) = model.alpha {
        let best = maximize(a, 0.1, 50.0, |v| {
            model.alpha = Some(v);
            score_rooted_fast(tree, links, ud, model, root_edge, pos)
        });
        model.alpha = Some(best);
    }
    if let Some(p) = model.pinv {
        let mut eval = |v| {
            model.pinv = Some(v);
            score_rooted_fast(tree, links, ud, model, root_edge, pos)
        };
        let best = maximize(p.max(1e-6), 1e-6, 0.99, &mut eval);
        model.pinv = Some(if eval(0.0) >= eval(best) { 0.0 } else { best });
    }
}

/// Pre-edge upper likelihood `A_{p -> c} = U[p] * (P(t_sib * r) D[sib])`, rescaled.
fn build_upper_pre(
    ud: &UnrestData,
    n: usize,
    upper_p: &UnrestPartial,
    sib: usize,
    p_sib: &Mat4,
    down_sib: Option<&UnrestPartial>,
) -> UnrestPartial {
    let m = ud.n_sites;
    let mut values = Vec::with_capacity(m);
    let mut scale = Vec::with_capacity(m);
    if sib < n {
        let lut = leaf_lut(p_sib);
        let rs = ud.row(sib);
        for j in 0..m {
            let mut x = upper_p.values[j].component_mul(&lut[rs[j] as usize]);
            let mut sc = upper_p.scale[j];
            let mx = x.max();
            if mx > 0.0 {
                x /= mx;
                sc += mx.ln();
            }
            values.push(x);
            scale.push(sc);
        }
    } else {
        let ds = down_sib.unwrap();
        for j in 0..m {
            let mut x = upper_p.values[j].component_mul(&(p_sib * ds.values[j]));
            let mut sc = upper_p.scale[j] + ds.scale[j];
            let mx = x.max();
            if mx > 0.0 {
                x /= mx;
                sc += mx.ln();
            }
            values.push(x);
            scale.push(sc);
        }
    }
    UnrestPartial { values, scale }
}

/// Propagate `U[c] = P(t * r)^T * A_{p -> c}`, rescaled, for the non-reversible forward transition `P`.
fn push_upper_down(pre: &UnrestPartial, p_edge: &Mat4) -> UnrestPartial {
    let pt = p_edge.transpose();
    let m = pre.values.len();
    let mut values = Vec::with_capacity(m);
    let mut scale = Vec::with_capacity(m);
    for j in 0..m {
        let mut x = pt * pre.values[j];
        let mut sc = pre.scale[j];
        let mx = x.max();
        if mx > 0.0 {
            x /= mx;
            sc += mx.ln();
        }
        values.push(x);
        scale.push(sc);
    }
    UnrestPartial { values, scale }
}

/// Evaluate exact rooted log-likelihood for candidate length `t` on directed edge `p -> c`
/// using precomputed `A_{p -> c}` and `D[c]` (`O(1)` in tree size).
#[allow(clippy::too_many_arguments)]
fn score_branch_from_upper_down(
    ud: &UnrestData,
    inv_logs: &[f64],
    model: &UnrestModel,
    classes: &[(f64, f64)],
    c: usize,
    pre: &[UnrestPartial],
    down_c: &[Option<&UnrestPartial>],
    t: f64,
) -> f64 {
    let m = ud.n_sites;
    let mut class_logs: Vec<Vec<f64>> = Vec::with_capacity(classes.len());
    for (k, &(rate, weight)) in classes.iter().enumerate() {
        let log_w = weight.ln();
        let p_mat = model.transition(t * rate);
        let a_vec = &pre[k];
        let mut logs = Vec::with_capacity(m);
        if let Some(dc) = down_c[k] {
            for j in 0..m {
                let prob = a_vec.values[j].dot(&(p_mat * dc.values[j]));
                logs.push(log_w + a_vec.scale[j] + dc.scale[j] + prob.max(0.0).ln());
            }
        } else {
            let lut = leaf_lut(&p_mat);
            let rc = ud.row(c);
            for j in 0..m {
                let prob = a_vec.values[j].dot(&lut[rc[j] as usize]);
                logs.push(log_w + a_vec.scale[j] + prob.max(0.0).ln());
            }
        }
        class_logs.push(logs);
    }
    mix_class_logs(ud, inv_logs, &class_logs)
}

/// Optimize all `2n - 2` rooted branch lengths in strictly `O(n)` time via downward + upper
/// directional message passing (no full-tree repruning inside 1D Brent iterations).
fn optimize_branches_rooted(
    tree: &mut Tree,
    links: &[[(usize, usize); 3]],
    ud: &UnrestData,
    model: &UnrestModel,
    root_edge: usize,
    pos: &mut f64,
) -> f64 {
    let classes = model.rate_classes();
    let inv_logs = ud.inv_logs(model);
    let [r_a, r_b] = tree.edges[root_edge].ends;
    let n_classes = classes.len();
    let n_nodes = 2 * tree.n - 2;

    // Downward partials indexed by [class][node] for all internal nodes in both subtrees.
    let mut down: Vec<Vec<Option<UnrestPartial>>> = (0..n_classes)
        .map(|k| {
            let rate = classes[k].0;
            let mats: Vec<Mat4> = tree
                .edges
                .iter()
                .map(|e| model.transition(e.length * rate))
                .collect();
            let mut table: Vec<Option<UnrestPartial>> = vec![None; n_nodes];
            fn fill_down(
                tree: &Tree,
                links: &[[(usize, usize); 3]],
                ud: &UnrestData,
                mats: &[Mat4],
                table: &mut [Option<UnrestPartial>],
                u: usize,
                parent: usize,
            ) {
                if u < tree.n {
                    return;
                }
                let mut kids = [(0usize, 0usize); 2];
                let mut count = 0usize;
                for &(v, e) in &links[u - tree.n] {
                    if v != parent {
                        kids[count] = (v, e);
                        count += 1;
                    }
                }
                let [(v1, e1), (v2, e2)] = kids;
                fill_down(tree, links, ud, mats, table, v1, u);
                fill_down(tree, links, ud, mats, table, v2, u);
                table[u] = Some(combine_two(
                    ud,
                    tree.n,
                    v1,
                    &mats[e1],
                    table[v1].as_ref(),
                    v2,
                    &mats[e2],
                    table[v2].as_ref(),
                ));
            }
            fill_down(tree, links, ud, &mats, &mut table, r_a, r_b);
            fill_down(tree, links, ud, &mats, &mut table, r_b, r_a);
            table
        })
        .collect();

    let mut len_a = (tree.edges[root_edge].length * *pos).clamp(1e-7, 10.0);
    let mut len_b = (tree.edges[root_edge].length * (1.0 - *pos)).clamp(1e-7, 10.0);
    {
        let pa_refs: Vec<Option<&UnrestPartial>> =
            (0..n_classes).map(|k| down[k][r_a].as_ref()).collect();
        let pb_refs: Vec<Option<&UnrestPartial>> =
            (0..n_classes).map(|k| down[k][r_b].as_ref()).collect();
        len_a = maximize(len_a, 1e-7, 10.0, |x| {
            score_split_from_partials(
                ud, &inv_logs, model, &classes, r_a, r_b, &pa_refs, &pb_refs, x, len_b,
            )
        });
        len_b = maximize(len_b, 1e-7, 10.0, |x| {
            score_split_from_partials(
                ud, &inv_logs, model, &classes, r_a, r_b, &pa_refs, &pb_refs, len_a, x,
            )
        });
    }

    let root_pi = UnrestPartial {
        values: vec![model.pi; ud.n_sites],
        scale: vec![0.0; ud.n_sites],
    };

    #[allow(clippy::too_many_arguments)]
    fn sweep_subtree(
        tree: &mut Tree,
        links: &[[(usize, usize); 3]],
        ud: &UnrestData,
        inv_logs: &[f64],
        model: &UnrestModel,
        classes: &[(f64, f64)],
        down: &mut [Vec<Option<UnrestPartial>>],
        u: usize,
        parent: usize,
        upper_u: &[UnrestPartial],
    ) {
        if u < tree.n {
            return;
        }
        let mut kids = [(0usize, 0usize); 2];
        let mut count = 0usize;
        for &(v, e) in &links[u - tree.n] {
            if v != parent {
                kids[count] = (v, e);
                count += 1;
            }
        }
        let n_classes = classes.len();
        for idx in 0..2 {
            let (c, ec) = kids[idx];
            let (sib, esib) = kids[1 - idx];
            let pre: Vec<UnrestPartial> = (0..n_classes)
                .map(|k| {
                    let p_sib = model.transition(tree.edges[esib].length * classes[k].0);
                    build_upper_pre(ud, tree.n, &upper_u[k], sib, &p_sib, down[k][sib].as_ref())
                })
                .collect();
            let dc_refs: Vec<Option<&UnrestPartial>> =
                (0..n_classes).map(|k| down[k][c].as_ref()).collect();
            let cur = tree.edges[ec].length;
            let best = maximize(cur, 1e-7, 10.0, |x| {
                score_branch_from_upper_down(ud, inv_logs, model, classes, c, &pre, &dc_refs, x)
            });
            tree.edges[ec].length = best;
            if c >= tree.n {
                let upper_c: Vec<UnrestPartial> = (0..n_classes)
                    .map(|k| {
                        let p_ec = model.transition(best * classes[k].0);
                        push_upper_down(&pre[k], &p_ec)
                    })
                    .collect();
                sweep_subtree(
                    tree, links, ud, inv_logs, model, classes, down, c, u, &upper_c,
                );
                // Refresh down[k][c] in O(1) after optimizing c's subtree so sibling gets exact partials.
                let mut c_kids = [(0usize, 0usize); 2];
                let mut cc = 0usize;
                for &(w, ew) in &links[c - tree.n] {
                    if w != u {
                        c_kids[cc] = (w, ew);
                        cc += 1;
                    }
                }
                let [(w1, ew1), (w2, ew2)] = c_kids;
                for (k, &(rate, _)) in classes.iter().enumerate() {
                    let p1 = model.transition(tree.edges[ew1].length * rate);
                    let p2 = model.transition(tree.edges[ew2].length * rate);
                    down[k][c] = Some(combine_two(
                        ud,
                        tree.n,
                        w1,
                        &p1,
                        down[k][w1].as_ref(),
                        w2,
                        &p2,
                        down[k][w2].as_ref(),
                    ));
                }
            }
        }
    }

    // Sweep subtree r_a with upper message from root + r_b.
    if r_a >= tree.n {
        let upper_a: Vec<UnrestPartial> = (0..n_classes)
            .map(|k| {
                let pa = model.transition(len_a * classes[k].0);
                let pb = model.transition(len_b * classes[k].0);
                let pre_a = build_upper_pre(ud, tree.n, &root_pi, r_b, &pb, down[k][r_b].as_ref());
                push_upper_down(&pre_a, &pa)
            })
            .collect();
        sweep_subtree(
            tree, links, ud, &inv_logs, model, &classes, &mut down, r_a, r_b, &upper_a,
        );
        // Refresh down[k][r_a] from its two children after sweeping r_a's subtree.
        let mut a_kids = [(0usize, 0usize); 2];
        let mut ac = 0usize;
        for &(w, ew) in &links[r_a - tree.n] {
            if w != r_b {
                a_kids[ac] = (w, ew);
                ac += 1;
            }
        }
        let [(w1, ew1), (w2, ew2)] = a_kids;
        for (k, &(rate, _)) in classes.iter().enumerate() {
            let p1 = model.transition(tree.edges[ew1].length * rate);
            let p2 = model.transition(tree.edges[ew2].length * rate);
            down[k][r_a] = Some(combine_two(
                ud,
                tree.n,
                w1,
                &p1,
                down[k][w1].as_ref(),
                w2,
                &p2,
                down[k][w2].as_ref(),
            ));
        }
    }

    // Sweep subtree r_b with upper message from root + updated r_a.
    if r_b >= tree.n {
        let upper_b: Vec<UnrestPartial> = (0..n_classes)
            .map(|k| {
                let pa = model.transition(len_a * classes[k].0);
                let pb = model.transition(len_b * classes[k].0);
                let pre_b = build_upper_pre(ud, tree.n, &root_pi, r_a, &pa, down[k][r_a].as_ref());
                push_upper_down(&pre_b, &pb)
            })
            .collect();
        sweep_subtree(
            tree, links, ud, &inv_logs, model, &classes, &mut down, r_b, r_a, &upper_b,
        );
        let mut b_kids = [(0usize, 0usize); 2];
        let mut bc = 0usize;
        for &(w, ew) in &links[r_b - tree.n] {
            if w != r_a {
                b_kids[bc] = (w, ew);
                bc += 1;
            }
        }
        let [(w1, ew1), (w2, ew2)] = b_kids;
        for (k, &(rate, _)) in classes.iter().enumerate() {
            let p1 = model.transition(tree.edges[ew1].length * rate);
            let p2 = model.transition(tree.edges[ew2].length * rate);
            down[k][r_b] = Some(combine_two(
                ud,
                tree.n,
                w1,
                &p1,
                down[k][w1].as_ref(),
                w2,
                &p2,
                down[k][w2].as_ref(),
            ));
        }
    }

    // Final O(1) root-split refinement on updated downward partials.
    let pa_refs: Vec<Option<&UnrestPartial>> =
        (0..n_classes).map(|k| down[k][r_a].as_ref()).collect();
    let pb_refs: Vec<Option<&UnrestPartial>> =
        (0..n_classes).map(|k| down[k][r_b].as_ref()).collect();
    len_a = maximize(len_a, 1e-7, 10.0, |x| {
        score_split_from_partials(
            ud, &inv_logs, model, &classes, r_a, r_b, &pa_refs, &pb_refs, x, len_b,
        )
    });
    len_b = maximize(len_b, 1e-7, 10.0, |x| {
        score_split_from_partials(
            ud, &inv_logs, model, &classes, r_a, r_b, &pa_refs, &pb_refs, len_a, x,
        )
    });
    let sum = (len_a + len_b).clamp(2e-7, 10.0);
    tree.edges[root_edge].length = sum;
    *pos = (len_a / sum).clamp(1e-4, 1.0 - 1e-4);
    score_split_from_partials(
        ud,
        &inv_logs,
        model,
        &classes,
        r_a,
        r_b,
        &pa_refs,
        &pb_refs,
        sum * *pos,
        sum * (1.0 - *pos),
    )
}

struct RootCandidate {
    edge: usize,
    pos: f64,
    lnl: f64,
}

fn evaluate_all_roots(
    tree: &Tree,
    links: &[[(usize, usize); 3]],
    ud: &UnrestData,
    model: &UnrestModel,
) -> Vec<RootCandidate> {
    let classes = model.rate_classes();
    let inv_logs = ud.inv_logs(model);
    let partials = all_directed_partials(tree, links, ud, model, &classes);
    let eval = |e: usize| -> RootCandidate {
        let [a, b] = tree.edges[e].ends;
        let total_len = tree.edges[e].length;
        let pa_refs: Vec<Option<&UnrestPartial>> =
            partials.iter().map(|c| c[2 * e].as_ref()).collect();
        let pb_refs: Vec<Option<&UnrestPartial>> =
            partials.iter().map(|c| c[2 * e + 1].as_ref()).collect();
        let score_pos = |p: f64| {
            let len_a = (total_len * p).clamp(0.0, 10.0);
            let len_b = (total_len * (1.0 - p)).clamp(0.0, 10.0);
            score_split_from_partials(
                ud, &inv_logs, model, &classes, a, b, &pa_refs, &pb_refs, len_a, len_b,
            )
        };
        let pos = maximize(0.5, 0.01, 0.99, score_pos);
        let lnl = score_pos(pos);
        RootCandidate { edge: e, pos, lnl }
    };
    if rayon::current_num_threads() > 1 && tree.edges.len() > 1 {
        (0..tree.edges.len()).into_par_iter().map(eval).collect()
    } else {
        (0..tree.edges.len()).map(eval).collect()
    }
}

fn clade_label(tree: &Tree, u: usize, parent: usize, names: &[String]) -> String {
    let mut ids = Vec::new();
    tree.leaves(u, parent, &mut ids);
    ids.sort_unstable();
    let shown: Vec<&str> = ids.iter().take(4).map(|&i| names[i].as_str()).collect();
    if ids.len() > 4 {
        format!("{} (+{})", shown.join(","), ids.len() - 4)
    } else {
        shown.join(",")
    }
}

fn format_name(s: &str) -> String {
    if s.chars().all(|c| c.is_alphanumeric() || "_.-".contains(c)) {
        s.to_string()
    } else {
        format!("'{}'", s.replace('\'', "''"))
    }
}

pub fn newick_rooted(
    tree: &Tree,
    names: &[String],
    root_edge: usize,
    pos: f64,
    support: &Supports,
    reps: usize,
) -> String {
    fn render(
        t: &Tree,
        u: usize,
        parent: usize,
        names: &[String],
        sup: &Supports,
        reps: usize,
    ) -> String {
        if u < t.n {
            return format_name(&names[u]);
        }
        let parts = t
            .children(u, parent)
            .map(|(v, i)| {
                format!(
                    "{}:{:.10}",
                    render(t, v, u, names, sup, reps),
                    t.edges[i].length
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        let mut node = format!("({parts})");
        if reps > 0 {
            let count = sup.get(&t.split(u, parent)).copied().unwrap_or_default();
            node.push_str(&format!("{:.2}", 100.0 * count as f64 / reps as f64));
        }
        node
    }
    let [a, b] = tree.edges[root_edge].ends;
    let total = tree.edges[root_edge].length;
    let len_a = total * pos;
    let len_b = total * (1.0 - pos);
    format!(
        "({}:{:.10},{}:{:.10});",
        render(tree, a, b, names, support, reps),
        len_a,
        render(tree, b, a, names, support, reps),
        len_b,
    )
}

struct UnrestFit {
    tree: Tree,
    model: UnrestModel,
    root_edge: usize,
    pos: f64,
    score: f64,
    roots: Vec<RootCandidate>,
}

fn fit_unrest(
    data: &Patterns,
    model_name: &str,
    starts: usize,
    spr: bool,
) -> Result<UnrestFit, String> {
    let gtr_name = model_name.replacen("UNREST", "GTR", 1);
    let (mut tree, gtr, gtr_score, _) = search(data, &gtr_name, starts, spr);
    if !gtr_score.is_finite() {
        return Err("non-finite GTR starting likelihood for UNREST".into());
    }
    let ud = UnrestData::from_patterns(data);
    let links = adjacency(&tree);
    let mut model = UnrestModel::from_reversible(&gtr);
    let init_edge = tree
        .edges
        .iter()
        .enumerate()
        .max_by(|x, y| x.1.length.total_cmp(&y.1.length))
        .map(|(i, _)| i)
        .unwrap_or(0);
    let mut pos = 0.5;
    optimize_model(&tree, &links, &ud, &mut model, init_edge, pos);

    // First full root scan across all 2n - 3 edges in O(n).
    let first_scan = evaluate_all_roots(&tree, &links, &ud, &model);
    let winner = first_scan
        .iter()
        .max_by(|x, y| x.lnl.total_cmp(&y.lnl))
        .ok_or("no candidate root edges")?;
    let mut root_edge = winner.edge;
    pos = winner.pos;

    // Alternating O(n) branch-length and rate-matrix refinement on the rooted tree.
    let mut prev = winner.lnl;
    for _ in 0..3 {
        let s = optimize_branches_rooted(&mut tree, &links, &ud, &model, root_edge, &mut pos);
        optimize_model(&tree, &links, &ud, &mut model, root_edge, pos);
        let cur = score_rooted_fast(&tree, &links, &ud, &model, root_edge, pos);
        if cur - prev < 1e-5 && s.is_finite() {
            break;
        }
        prev = cur;
    }
    // Final O(n) scan of all 2n - 3 edges under the converged model and branch lengths.
    let mut roots = evaluate_all_roots(&tree, &links, &ud, &model);
    roots.sort_by(|x, y| y.lnl.total_cmp(&x.lnl));
    let best = &roots[0];
    root_edge = best.edge;
    pos = best.pos;
    let score = best.lnl;
    if !score.is_finite() {
        return Err("non-finite UNREST likelihood".into());
    }
    Ok(UnrestFit {
        tree,
        model,
        root_edge,
        pos,
        score,
        roots,
    })
}

pub fn run(args: &Args, now: Instant) -> Result<(), Box<dyn std::error::Error>> {
    if args.partitions.is_some() || args.datatype.as_deref() == Some("aa") {
        return Err("UNREST requires single-partition nucleotide (DNA) alignment".into());
    }
    if args.model.contains("+R") || args.model.contains("+F") {
        return Err("UNREST supports optional +I and +G4 modifiers only".into());
    }
    if matches!(
        args.support.as_str(),
        "tbe" | "sh-alrt" | "sh-alrt+ufb" | "abayes" | "ufb"
    ) {
        return Err(format!(
            "UNREST supports standard bootstrap (--support bootstrap) or none, not {}",
            args.support
        )
        .into());
    }
    let a = Alignment::parse(&fs::read_to_string(&args.input)?)?;
    let d = a.patterns(0);
    if args.nj_only {
        println!("{}", d.start().newick(&a.names, &Supports::new(), 0));
        return Ok(());
    }
    let spr = args.search == "SPR";
    let UnrestFit {
        tree,
        model,
        root_edge,
        pos,
        score,
        roots,
    } = fit_unrest(&d, &args.model, args.starts, spr)?;

    // Optional bootstrap replicates (unrooted topology splits projected onto rooted tree).
    let mut support = Supports::new();
    let mut boot_trees = String::new();
    if args.bootstrap > 0 && args.support != "none" {
        let gtr_name = args.model.replacen("UNREST", "GTR", 1);
        let boot: Result<Vec<_>, String> = (1..=args.bootstrap)
            .into_par_iter()
            .map(|i| {
                let (t, _, s, _) = search(&a.patterns(i as u64), &gtr_name, args.starts, spr);
                if !s.is_finite() {
                    return Err(format!("invalid bootstrap replicate {i}"));
                }
                Ok((t.newick(&a.names, &Supports::new(), 0), t.splits()))
            })
            .collect();
        for (nwk, splits) in boot? {
            boot_trees.push_str(&nwk);
            boot_trees.push('\n');
            for split in splits {
                *support.entry(split).or_default() += 1;
            }
        }
    }

    let max_ll = roots[0].lnl;
    let denom: f64 = roots.iter().map(|r| (r.lnl - max_ll).exp()).sum();
    let best_prob = if denom > 0.0 { 1.0 / denom } else { 1.0 };

    let prefix = format!("{}.phyrust", args.input);
    if args.bootstrap > 0 && args.support != "none" {
        fs::write(format!("{prefix}.boot"), boot_trees)?;
    }

    // Write <prefix>.roots.tsv sorted by descending lnL.
    {
        let mut tsv = std::io::BufWriter::new(fs::File::create(format!("{prefix}.roots.tsv"))?);
        writeln!(
            tsv,
            "edge\tlnL\tdeltaL\troot_prob\tposition\tleft_taxa\tright_taxa"
        )?;
        for r in &roots {
            let [u, v] = tree.edges[r.edge].ends;
            let delta = (max_ll - r.lnl).max(0.0);
            let prob = (r.lnl - max_ll).exp() / denom;
            let left = clade_label(&tree, u, v, &a.names);
            let right = clade_label(&tree, v, u, &a.names);
            writeln!(
                tsv,
                "{}\t{:.10}\t{:.6}\t{:.6}\t{:.4}\t{}\t{}",
                r.edge, r.lnl, delta, prob, r.pos, left, right
            )?;
        }
        tsv.flush()?;
    }

    // Parameter count: (2n - 2) rooted branch lengths + 11 free rates + optional +I/+G4.
    let k = (2 * tree.n - 2)
        + 11
        + usize::from(model.pinv.is_some())
        + usize::from(model.alpha.is_some());
    let len = a.rows[0].len();
    let criteria = Criteria::from_count(k, len, score);

    let mut stats = format!(
        "model={}\ndatatype=nt\ntaxa={}\nlnL={score:.10}\nrooted=true\nroot_edge={root_edge}\nroot_prob={best_prob:.6}\nroot_position={pos:.4}\nbootstrap={}\nsupport_method={}\nsearch={}\nstarts={}\ntime={:.3} seconds\n",
        args.model,
        tree.n,
        args.bootstrap,
        args.support,
        args.search,
        args.starts,
        now.elapsed().as_secs_f64()
    );
    writeln!(stats, "k={k}\nAIC={}\nBIC={}", criteria.aic, criteria.bic)?;
    if let Some(v) = criteria.aicc {
        writeln!(stats, "AICc={v}")?;
    }
    writeln!(stats, "frequencies={:?}", model.pi.as_slice())?;
    writeln!(stats, "unrest_rates={:?}", model.rates)?;
    if let Some(alpha) = model.alpha {
        writeln!(stats, "gamma={alpha}")?;
    }
    if let Some(p) = model.pinv {
        writeln!(stats, "pinv={p}")?;
    }
    if !args.no_signals {
        crate::signal::write(&format!("{prefix}.signals.tsv"), &tree, &d, &a.names)?;
        let failed =
            crate::linked::write_composition_public(&format!("{prefix}.composition.tsv"), &a, 4)?;
        writeln!(stats, "composition_failed={failed}")?;
    }
    fs::write(format!("{prefix}.stats"), &stats)?;
    let nwk = newick_rooted(
        &tree,
        &a.names,
        root_edge,
        pos,
        &support,
        if args.support == "none" {
            0
        } else {
            args.bootstrap
        },
    );
    fs::write(format!("{prefix}.treefile"), nwk)?;
    print!("{stats}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ml::Model;

    #[test]
    fn unrest_stationary_distribution_and_transition_matrix() {
        let rates = [1.5, 4.2, 0.8, 0.9, 1.1, 3.7, 2.8, 0.6, 1.4, 0.7, 5.1, 1.0];
        let m = UnrestModel::from_rates(rates, None, None);
        // Stationary pi^T Q = 0 and sum(pi) = 1.
        assert!((m.pi.sum() - 1.0).abs() < 1e-12);
        let pi_q = m.q_norm.transpose() * m.pi;
        assert!(pi_q.amax() < 1e-12, "pi^T Q = {pi_q:?}");
        // Expected rate normalized to 1.0.
        assert!((-m.pi.dot(&m.q_norm.diagonal()) - 1.0).abs() < 1e-12);
        // Transition matrix row sums = 1.0 and preserves stationary distribution.
        let p = m.transition(0.35);
        for i in 0..4 {
            assert!((p.row(i).sum() - 1.0).abs() < 1e-12);
        }
        let pi_p = p.transpose() * m.pi;
        assert!((pi_p - m.pi).amax() < 1e-12);
    }

    #[test]
    fn unrest_matches_gtr_when_reversible_regardless_of_root() {
        let a = Alignment::parse(
            ">a\nACGTACGTACGTACGTAAAACCCC\n\
             >b\nACGTACGTACGTACGTTTTTCCCC\n\
             >c\nTGCAACGTACGTACGTAAAAGGGG\n\
             >d\nTGCAACGTACGTACGTTTTTGGGG\n",
        )
        .unwrap();
        let d = a.patterns(0);
        let (tree, gtr, _, _) = search(&d, "GTR+G4", 1, false);
        let gtr_ll = tree.score(&d, &gtr, tree.n);
        let unrest = UnrestModel::from_reversible(&gtr);
        let mut root_lls = Vec::new();
        for e in 0..tree.edges.len() {
            for pos in [0.15, 0.5, 0.85] {
                let ll = score_rooted(&tree, &d, &unrest, e, pos);
                root_lls.push(ll);
                assert!(
                    (ll - gtr_ll).abs() < 1e-6,
                    "edge {e} pos {pos}: unrest={ll} gtr={gtr_ll}"
                );
            }
        }
        let spread = root_lls.iter().copied().fold(f64::NEG_INFINITY, f64::max)
            - root_lls.iter().copied().fold(f64::INFINITY, f64::min);
        assert!(spread < 1e-9, "reversible UNREST root spread {spread}");
        // Also verify uniform-rate GTR equivalence.
        let mut gtr_u = Model::new("GTR", &d);
        gtr_u.rates = [1.2, 3.5, 0.8, 1.4, 4.1, 1.0];
        let unrest_u = UnrestModel::from_reversible(&gtr_u);
        let l0 = score_rooted(&tree, &d, &unrest_u, 0, 0.3);
        let l1 = score_rooted(&tree, &d, &unrest_u, tree.edges.len() - 1, 0.7);
        assert!((l0 - l1).abs() < 1e-10);
    }

    #[test]
    fn unrest_is_non_reversible_and_sensitive_to_root_placement() {
        // Strongly directional (non-reversible) alignment with asymmetric A->G / C->T bias.
        let a = Alignment::parse(
            ">a\nAAAAAAAAAACCCCCCCCCCGGGGGGGGGGTTTTTTTTTT\n\
             >b\nAAAAAGGGGGCCCCCTTTTTGGGGGGGGGGTTTTTTTTTT\n\
             >c\nGGGGGGGGGGTTTTTTTTTTGGGGGGGGGGTTTTTTTTTT\n\
             >d\nGGGGGGGGGGTTTTTTTTTTAAAAAAAAAACCCCCCCCCC\n",
        )
        .unwrap();
        let d = a.patterns(0);
        let tree = d.start();
        // Strongly non-reversible rate matrix (A->G and C->T much faster than reverse).
        let rates = [0.2, 8.0, 0.2, 0.2, 0.2, 8.0, 0.3, 0.2, 0.2, 0.2, 0.3, 1.0];
        let m = UnrestModel::from_rates(rates, None, None);
        let scores: Vec<f64> = (0..tree.edges.len())
            .map(|e| score_rooted(&tree, &d, &m, e, 0.5))
            .collect();
        let min_s = scores.iter().copied().fold(f64::INFINITY, f64::min);
        let max_s = scores.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        assert!(
            max_s - min_s > 0.1,
            "expected root-sensitive likelihood under non-reversible Q: {scores:?}"
        );
    }

    #[test]
    fn unrest_fit_and_rooted_newick() {
        let a = Alignment::parse(
            ">t1\nACGTACGTACGTAAAACCCCGGGGTTTT\n\
             >t2\nACGTACGTACGTAAAACCCCGGGGTTTC\n\
             >t3\nACGTACGTACGTAAAACCCAGGGTTTTT\n\
             >t4\nACGTACGTACGTAAAAGGGAGGGGTTTT\n\
             >t5\nTGCAACGTTCGTGGGGCCCCAAAATTTT\n",
        )
        .unwrap();
        let d = a.patterns(0);
        let UnrestFit {
            tree,
            model,
            root_edge,
            pos,
            score,
            roots,
        } = fit_unrest(&d, "UNREST+G4", 1, false).unwrap();
        assert!(score.is_finite());
        assert_eq!(roots.len(), 2 * tree.n - 3);
        assert!(model.alpha.is_some());
        let nwk = newick_rooted(&tree, &a.names, root_edge, pos, &Supports::new(), 0);
        assert!(nwk.starts_with('(') && nwk.ends_with(");"));
        for name in &a.names {
            assert!(nwk.contains(name), "{nwk}");
        }
    }

    #[test]
    fn up_down_root_scan_and_branch_sweep_match_bruteforce_non_reversible() {
        // 7-taxon alignment with asymmetric sites + ambiguity + invariant columns.
        let a = Alignment::parse(
            ">t1\nAAAAAACCCCCGGGGGGTTTTTTACGTN-AAAA\n\
             >t2\nAAAAGGCCCCCGGAGGGTTTTTTACGTAAAAAA\n\
             >t3\nGGGGGGTTTTTGGAGGGTTTTTTCCGTAAAAAA\n\
             >t4\nGGGGGGTTTTTAAAGGTTTTTTTGCGTAAAAAA\n\
             >t5\nCCGGGGTTTTTAAAGGTTTTTTTGCGTAAAAAA\n\
             >t6\nCCGGTTTTTTTAAACCCCCCCGTGCGTAAAAAA\n\
             >t7\nTTTTTTAAAAAAGGGGGCCCCCGTCGTAAAAAA\n",
        )
        .unwrap();
        let d = a.patterns(0);
        let ud = UnrestData::from_patterns(&d);
        let mut tree = d.start();
        for (i, e) in tree.edges.iter_mut().enumerate() {
            e.length = 0.05 + 0.04 * (i as f64);
        }
        let links = adjacency(&tree);
        // Strongly non-reversible UNREST+I+G4 model.
        let rates = [0.25, 7.5, 0.4, 1.9, 0.3, 6.2, 2.8, 0.5, 1.3, 0.6, 4.9, 1.0];
        let model = UnrestModel::from_rates(rates, Some(0.65), Some(0.18));
        let classes = model.rate_classes();
        let inv_logs = ud.inv_logs(&model);
        let partials = all_directed_partials(&tree, &links, &ud, &model, &classes);

        // 1. Verify O(n) up/down partials match brute-force score_rooted on EVERY edge and pos.
        for e in 0..tree.edges.len() {
            let [u, v] = tree.edges[e].ends;
            let pa_refs: Vec<Option<&UnrestPartial>> =
                partials.iter().map(|c| c[2 * e].as_ref()).collect();
            let pb_refs: Vec<Option<&UnrestPartial>> =
                partials.iter().map(|c| c[2 * e + 1].as_ref()).collect();
            for pos in [0.12, 0.47, 0.88] {
                let len_a = tree.edges[e].length * pos;
                let len_b = tree.edges[e].length * (1.0 - pos);
                let fast = score_split_from_partials(
                    &ud, &inv_logs, &model, &classes, u, v, &pa_refs, &pb_refs, len_a, len_b,
                );
                let fast_direct = score_rooted_fast(&tree, &links, &ud, &model, e, pos);
                let brute = score_rooted(&tree, &d, &model, e, pos);
                assert!(
                    (fast - brute).abs() < 1e-11,
                    "up/down mismatch edge={e} pos={pos}: fast={fast} brute={brute}"
                );
                assert!(
                    (fast_direct - brute).abs() < 1e-11,
                    "fast_direct mismatch edge={e} pos={pos}: fast={fast_direct} brute={brute}"
                );
            }
        }

        // 2. Verify O(n) optimize_branches_rooted increases likelihood monotonically and matches
        // brute-force score_rooted to < 1e-10 after the full sweep.
        let root_edge = 3;
        let mut pos = 0.4;
        let before = score_rooted(&tree, &d, &model, root_edge, pos);
        let swept = optimize_branches_rooted(&mut tree, &links, &ud, &model, root_edge, &mut pos);
        let after = score_rooted(&tree, &d, &model, root_edge, pos);
        assert!(
            (swept - after).abs() < 1e-10,
            "branch sweep return={swept} vs brute={after}"
        );
        assert!(
            after >= before - 1e-9,
            "branch sweep regressed: before={before} after={after}"
        );
    }
}
