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

fn tip_partials(data: &Patterns, tip: usize) -> Vec<Vec4> {
    data.columns
        .iter()
        .map(|(col, _)| {
            let mask = col[tip];
            Vec4::from_fn(|i, _| f64::from(mask & (1 << i) != 0))
        })
        .collect()
}

#[allow(clippy::too_many_arguments)]
fn prune_directed(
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
        let child = prune_directed(tree, links, data, model, rate, v, u, scale);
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

/// Exact directed rooted log-likelihood placing the root on `edge_idx = (a, b)`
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
    score_rooted_with_links(tree, &links, data, model, edge_idx, pos)
}

fn score_rooted_with_links(
    tree: &Tree,
    links: &[[(usize, usize); 3]],
    data: &Patterns,
    model: &UnrestModel,
    edge_idx: usize,
    pos: f64,
) -> f64 {
    let [a, b] = tree.edges[edge_idx].ends;
    let total_len = tree.edges[edge_idx].length;
    let len_a = (total_len * pos).clamp(0.0, 10.0);
    let len_b = (total_len * (1.0 - pos)).clamp(0.0, 10.0);
    score_split_lengths(tree, links, data, model, a, b, len_a, len_b)
}

#[allow(clippy::too_many_arguments)]
fn score_split_lengths(
    tree: &Tree,
    links: &[[(usize, usize); 3]],
    data: &Patterns,
    model: &UnrestModel,
    a: usize,
    b: usize,
    len_a: f64,
    len_b: f64,
) -> f64 {
    let m = data.columns.len();
    let classes = model.rate_classes();
    let pinv = model.pinv.unwrap_or(0.0);
    let mut class_logs: Vec<Vec<f64>> = Vec::with_capacity(classes.len());
    for &(rate, weight) in &classes {
        let mut scale = vec![weight.ln(); m];
        let la = prune_directed(tree, links, data, model, rate, a, b, &mut scale);
        let lb = prune_directed(tree, links, data, model, rate, b, a, &mut scale);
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

fn optimize_model(
    tree: &Tree,
    links: &[[(usize, usize); 3]],
    data: &Patterns,
    model: &mut UnrestModel,
    root_edge: usize,
    pos: f64,
) {
    for k in 0..11 {
        let cur = model.rates[k];
        let best = maximize(cur, 1e-3, 50.0, |v| {
            model.rates[k] = v;
            model.rebuild();
            score_rooted_with_links(tree, links, data, model, root_edge, pos)
        });
        model.rates[k] = best;
        model.rebuild();
    }
    if let Some(a) = model.alpha {
        let best = maximize(a, 0.1, 50.0, |v| {
            model.alpha = Some(v);
            score_rooted_with_links(tree, links, data, model, root_edge, pos)
        });
        model.alpha = Some(best);
    }
    if let Some(p) = model.pinv {
        let mut eval = |v| {
            model.pinv = Some(v);
            score_rooted_with_links(tree, links, data, model, root_edge, pos)
        };
        let best = maximize(p.max(1e-6), 1e-6, 0.99, &mut eval);
        model.pinv = Some(if eval(0.0) >= eval(best) { 0.0 } else { best });
    }
}

fn optimize_branches_rooted(
    tree: &mut Tree,
    links: &[[(usize, usize); 3]],
    data: &Patterns,
    model: &UnrestModel,
    root_edge: usize,
    pos: &mut f64,
) -> f64 {
    let [a, b] = tree.edges[root_edge].ends;
    let mut len_a = (tree.edges[root_edge].length * *pos).clamp(1e-7, 10.0);
    let mut len_b = (tree.edges[root_edge].length * (1.0 - *pos)).clamp(1e-7, 10.0);
    len_a = maximize(len_a, 1e-7, 10.0, |x| {
        score_split_lengths(tree, links, data, model, a, b, x, len_b)
    });
    len_b = maximize(len_b, 1e-7, 10.0, |x| {
        score_split_lengths(tree, links, data, model, a, b, len_a, x)
    });
    let sum = (len_a + len_b).clamp(2e-7, 10.0);
    tree.edges[root_edge].length = sum;
    *pos = (len_a / sum).clamp(1e-4, 1.0 - 1e-4);

    let mut score = score_rooted_with_links(tree, links, data, model, root_edge, *pos);
    for e in 0..tree.edges.len() {
        if e == root_edge {
            continue;
        }
        let cur = tree.edges[e].length;
        let best = maximize(cur, 1e-7, 10.0, |x| {
            tree.edges[e].length = x;
            score_rooted_with_links(tree, links, data, model, root_edge, *pos)
        });
        tree.edges[e].length = best;
        score = score_rooted_with_links(tree, links, data, model, root_edge, *pos);
    }
    score
}

struct RootCandidate {
    edge: usize,
    pos: f64,
    lnl: f64,
}

fn evaluate_all_roots(
    tree: &Tree,
    links: &[[(usize, usize); 3]],
    data: &Patterns,
    model: &UnrestModel,
) -> Vec<RootCandidate> {
    let eval = |e: usize| -> RootCandidate {
        let pos = maximize(0.5, 0.01, 0.99, |p| {
            score_rooted_with_links(tree, links, data, model, e, p)
        });
        let lnl = score_rooted_with_links(tree, links, data, model, e, pos);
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
    optimize_model(&tree, &links, data, &mut model, init_edge, pos);

    // First full root scan across all 2n - 3 edges.
    let first_scan = evaluate_all_roots(&tree, &links, data, &model);
    let winner = first_scan
        .iter()
        .max_by(|x, y| x.lnl.total_cmp(&y.lnl))
        .ok_or("no candidate root edges")?;
    let mut root_edge = winner.edge;
    pos = winner.pos;

    // Alternating branch-length and rate-matrix refinement on the rooted tree.
    let mut prev = winner.lnl;
    for _ in 0..3 {
        let s = optimize_branches_rooted(&mut tree, &links, data, &model, root_edge, &mut pos);
        optimize_model(&tree, &links, data, &mut model, root_edge, pos);
        let cur = score_rooted_with_links(&tree, &links, data, &model, root_edge, pos);
        if cur - prev < 1e-5 && s.is_finite() {
            break;
        }
        prev = cur;
    }
    // Final scan of all 2n - 3 edges under the converged model and branch lengths.
    let mut roots = evaluate_all_roots(&tree, &links, data, &model);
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
}
