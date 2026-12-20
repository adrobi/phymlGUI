//! Built-in phylogenetic diagnostics:
//! - Compositional homogeneity chi-square test per taxon
//! - RELL topology tests (KH, SH, ELW) across distinct candidate topologies
//! - Likelihood-based site concordance factors (sCF_L, Mo et al., 2023)
use super::*;
use statrs::distribution::{Binomial, ChiSquared, Continuous, ContinuousCDF, DiscreteCDF, Normal};

/// Per-taxon compositional homogeneity test against alignment average frequencies.
/// Writes `<prefix>.composition.tsv` and returns the number of taxa failing at p < 0.05.
pub(super) fn write_composition(
    path: &str,
    alignment: &Alignment,
    states: usize,
) -> io::Result<usize> {
    let n = alignment.names.len();
    let mut taxon_counts = vec![vec![0u64; states]; n];
    let mut totals = vec![0u64; n];
    let mut global = vec![0u64; states];
    let mut global_total = 0u64;
    for (i, row) in alignment.rows.iter().enumerate() {
        for &mask in row {
            if mask.is_power_of_two() {
                let s = mask.trailing_zeros() as usize;
                if s < states {
                    taxon_counts[i][s] += 1;
                    totals[i] += 1;
                    global[s] += 1;
                    global_total += 1;
                }
            }
        }
    }
    let active: Vec<usize> = (0..states).filter(|&s| global[s] > 0).collect();
    let df = active.len().saturating_sub(1);
    let dist = (df > 0).then(|| ChiSquared::new(df as f64).unwrap());
    let mut tsv = std::io::BufWriter::new(fs::File::create(path)?);
    use std::io::Write as IoWrite;
    writeln!(tsv, "taxon\tsites\tchi2\tdf\tp_value\tstatus")?;
    let mut failed = 0usize;
    for (i, name) in alignment.names.iter().enumerate() {
        let ni = totals[i];
        if ni == 0 || df == 0 || global_total == 0 {
            writeln!(tsv, "{name}\t{ni}\t0.00000\t{df}\t1.000000\tpassed")?;
            continue;
        }
        let mut chi2 = 0.0;
        for &s in &active {
            let expected = (ni as f64) * (global[s] as f64 / global_total as f64);
            let diff = taxon_counts[i][s] as f64 - expected;
            chi2 += diff * diff / expected;
        }
        let p = (1.0 - dist.as_ref().unwrap().cdf(chi2)).clamp(0.0, 1.0);
        let status = if p < 0.05 {
            failed += 1;
            "failed"
        } else {
            "passed"
        };
        writeln!(tsv, "{name}\t{ni}\t{chi2:.5}\t{df}\t{p:.6}\t{status}")?;
    }
    tsv.flush()?;
    Ok(failed)
}

/// Multiscale bootstrap Approximately Unbiased (AU) test (Shimodaira, 2002,
/// Systematic Biology 51:492-508) across 10 scales r in [0.5, 1.4].
pub(super) fn compute_au_pvalues(
    site_lls: &[Vec<f64>],
    weights: &[usize],
    replicates: usize,
) -> Vec<f64> {
    const SCALES: [f64; 10] = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4];
    let k = site_lls.len();
    let m = weights.len();
    let total_sites: usize = weights.iter().sum();
    if k < 2 || m == 0 || total_sites == 0 || replicates == 0 {
        return vec![1.0; k];
    }
    let site_to_pat: Vec<usize> = if total_sites <= 2048 {
        let mut v = Vec::with_capacity(total_sites);
        for (j, &w) in weights.iter().enumerate() {
            for _ in 0..w {
                v.push(j);
            }
        }
        v
    } else {
        Vec::new()
    };
    let probs: Vec<f64> = weights
        .iter()
        .map(|&w| w as f64 / total_sites as f64)
        .collect();

    let eval_scale = |(s_idx, &scale): (usize, &f64)| -> Vec<usize> {
        let n_draw = ((scale * total_sites as f64).round() as usize).max(1);
        let mut rng = StdRng::seed_from_u64(0xA020_2600 + s_idx as u64);
        let mut wins = vec![0usize; k];
        let mut counts = vec![0u32; m];
        let mut scores = vec![0.0; k];
        for _ in 0..replicates {
            counts.fill(0);
            if !site_to_pat.is_empty() {
                for _ in 0..n_draw {
                    counts[site_to_pat[rng.gen_range(0..total_sites)]] += 1;
                }
            } else {
                let mut rem_n = n_draw as u64;
                let mut rem_p = 1.0_f64;
                for j in 0..m {
                    if rem_n == 0 {
                        break;
                    }
                    if j + 1 == m || probs[j] >= rem_p {
                        counts[j] = rem_n as u32;
                        break;
                    }
                    let pj = (probs[j] / rem_p).clamp(0.0, 1.0);
                    let drawn = if pj <= 0.0 {
                        0
                    } else if pj >= 1.0 {
                        rem_n
                    } else {
                        let dist = Binomial::new(pj, rem_n).unwrap();
                        let u: f64 = rng.gen();
                        dist.inverse_cdf(u)
                    };
                    counts[j] = drawn as u32;
                    rem_n -= drawn;
                    rem_p -= probs[j];
                }
            }
            scores.fill(0.0);
            for j in 0..m {
                let c = counts[j];
                if c > 0 {
                    let cf = c as f64;
                    for t in 0..k {
                        scores[t] += cf * site_lls[t][j];
                    }
                }
            }
            let best_t = scores
                .iter()
                .enumerate()
                .max_by(|a, b| a.1.total_cmp(b.1))
                .map(|(idx, _)| idx)
                .unwrap_or(0);
            wins[best_t] += 1;
        }
        wins
    };

    let scale_wins: Vec<Vec<usize>> = if rayon::current_num_threads() > 1 {
        SCALES
            .iter()
            .enumerate()
            .collect::<Vec<_>>()
            .into_par_iter()
            .map(eval_scale)
            .collect()
    } else {
        SCALES.iter().enumerate().map(eval_scale).collect()
    };

    let norm = Normal::new(0.0, 1.0).unwrap();
    let bf = replicates as f64;
    let mut au = vec![0.0; k];
    for (t, au_slot) in au.iter_mut().enumerate() {
        let mut s11 = 0.0;
        let mut s12 = 0.0;
        let mut s22 = 0.0;
        let mut t1 = 0.0;
        let mut t2 = 0.0;
        let mut interior = 0usize;
        let mut all_one = true;
        let mut all_zero = true;
        for (s_idx, &r) in SCALES.iter().enumerate() {
            let w_cnt = scale_wins[s_idx][t];
            if w_cnt < replicates {
                all_one = false;
            }
            if w_cnt > 0 {
                all_zero = false;
            }
            if w_cnt > 0 && w_cnt < replicates {
                let b = w_cnt as f64 / bf;
                let z = -norm.inverse_cdf(b);
                let phi = norm.pdf(z);
                let wt = bf * phi * phi / (b * (1.0 - b));
                let sr = r.sqrt();
                let inv_sr = 1.0 / sr;
                s11 += wt * r;
                s12 += wt;
                s22 += wt / r;
                t1 += wt * sr * z;
                t2 += wt * inv_sr * z;
                interior += 1;
            }
        }
        if all_one {
            *au_slot = 1.0;
        } else if all_zero {
            *au_slot = 0.0;
        } else if interior >= 2 {
            let det = s11 * s22 - s12 * s12;
            if det.abs() > 1e-18 {
                let d = (s22 * t1 - s12 * t2) / det;
                let c = (-s12 * t1 + s11 * t2) / det;
                *au_slot = norm.cdf(c - d).clamp(0.0, 1.0);
            } else {
                // Degenerate weights: fall back to r = 1.0 bootstrap probability.
                *au_slot = (scale_wins[5][t] as f64 / bf).clamp(0.0, 1.0);
            }
        } else {
            *au_slot = (scale_wins[5][t] as f64 / bf).clamp(0.0, 1.0);
        }
    }
    au
}

/// RELL topology tests (KH, SH, AU, ELW) across distinct finalist topologies.
/// Writes `<prefix>.tests.tsv` when at least 2 topologies are provided.
pub(super) fn write_topology_tests(
    path: &str,
    candidates: &[(Tree, Vec<Block>, f64)],
    replicates: usize,
) -> io::Result<()> {
    if candidates.len() < 2 {
        return Ok(());
    }
    let k = candidates.len();
    let weights: Vec<usize> = candidates[0]
        .1
        .iter()
        .flat_map(|b| b.data.columns.iter().map(|(_, w)| *w))
        .collect();
    let site_lls: Vec<Vec<f64>> = candidates
        .iter()
        .map(|(tree, blocks, _)| {
            let links = adjacency(tree);
            let mut v = Vec::with_capacity(weights.len());
            for b in blocks {
                let terms = b.terms_with_links(tree, &links, 0, &mut []);
                v.extend(b.site_log_likes(&terms, tree.edges[0].length));
            }
            v
        })
        .collect();
    let totals: Vec<f64> = site_lls
        .iter()
        .map(|ll| {
            ll.iter()
                .zip(&weights)
                .map(|(&x, &w)| x * w as f64)
                .sum::<f64>()
        })
        .collect();
    let best_idx = totals
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .unwrap()
        .0;
    let best_ll = totals[best_idx];
    let deltas: Vec<f64> = totals.iter().map(|&v| (best_ll - v).max(0.0)).collect();

    let rell = support::rell_weights(&weights, replicates, 0x7E57_2026);
    let mut rep_scores = vec![vec![0.0; replicates]; k];
    for (r, w) in rell.iter().enumerate() {
        for (t, ll) in site_lls.iter().enumerate() {
            let mut sum = 0.0;
            for (&c, &x) in w.iter().zip(ll) {
                if c > 0 {
                    sum += c as f64 * x;
                }
            }
            rep_scores[t][r] = sum;
        }
    }
    let means: Vec<f64> = rep_scores
        .iter()
        .map(|v| v.iter().sum::<f64>() / replicates as f64)
        .collect();
    let mut p_kh = vec![0usize; k];
    let mut p_sh = vec![0usize; k];
    let mut elw = vec![0.0; k];
    for r in 0..replicates {
        let mut centered = Vec::with_capacity(k);
        let mut max_centered = f64::NEG_INFINITY;
        let mut max_raw = f64::NEG_INFINITY;
        for t in 0..k {
            let c = rep_scores[t][r] - means[t];
            centered.push(c);
            max_centered = max_centered.max(c);
            max_raw = max_raw.max(rep_scores[t][r]);
        }
        let mut denom = 0.0;
        let mut exps = Vec::with_capacity(k);
        for score_vec in &rep_scores {
            let e = (score_vec[r] - max_raw).exp();
            exps.push(e);
            denom += e;
        }
        for t in 0..k {
            elw[t] += exps[t] / denom;
            if max_centered - centered[t] >= deltas[t] - 1e-12 {
                p_sh[t] += 1;
            }
            if t == best_idx {
                let best_alt_gap = (0..k)
                    .filter(|&j| j != best_idx)
                    .map(|j| centered[j] - centered[best_idx])
                    .fold(f64::NEG_INFINITY, f64::max);
                let second_delta = deltas
                    .iter()
                    .enumerate()
                    .filter(|&(j, _)| j != best_idx)
                    .map(|(_, &d)| d)
                    .fold(f64::INFINITY, f64::min);
                if best_alt_gap < second_delta {
                    p_kh[t] += 1;
                }
            } else if centered[t] - centered[best_idx] >= deltas[t] - 1e-12 {
                p_kh[t] += 1;
            }
        }
    }
    let p_au = compute_au_pvalues(&site_lls, &weights, replicates);
    let mut tsv = std::io::BufWriter::new(fs::File::create(path)?);
    use std::io::Write as IoWrite;
    writeln!(tsv, "rank\tlnL\tdeltaL\tp_KH\tp_SH\tp_AU\tc_ELW")?;
    for t in 0..k {
        writeln!(
            tsv,
            "{}\t{:.10}\t{:.6}\t{:.4}\t{:.4}\t{:.4}\t{:.4}",
            t + 1,
            totals[t],
            deltas[t],
            p_kh[t] as f64 / replicates as f64,
            p_sh[t] as f64 / replicates as f64,
            p_au[t],
            elw[t] / replicates as f64
        )?;
    }
    tsv.flush()?;
    Ok(())
}

/// Likelihood-based site concordance factors (Mo et al., 2023) for internal edges.
/// Returns `(sCF_L, sDF1_L, sDF2_L)` in percentages keyed by edge index.
pub(super) fn scf_likelihood(tree: &Tree, block: &Block) -> BTreeMap<usize, [f64; 3]> {
    let links = adjacency(tree);
    let edges = dfs_internal_edges(tree);
    if edges.is_empty() {
        return BTreeMap::new();
    }
    let states = block.pi.len();
    let m = block.data.columns.len();
    let classes = block.rate_classes();
    let pi = &block.pi;

    let eval_edge = |e: usize| -> (usize, [f64; 3]) {
        let [u, v] = tree.edges[e].ends;
        let t_mid = tree.edges[e].length.clamp(1e-5, 5.0);
        // Collect the 4 leaf groups and path distances from u (for A, B) and v (for C, D).
        let mut groups: Vec<Vec<(usize, f64)>> = Vec::with_capacity(4);
        for (node, parent) in [(u, v), (v, u)] {
            for &(child, edge_idx) in &links[node - tree.n] {
                if child == parent {
                    continue;
                }
                let mut tips = Vec::new();
                let mut stack = vec![(child, node, tree.edges[edge_idx].length)];
                while let Some((x, p, dist)) = stack.pop() {
                    if x < tree.n {
                        tips.push((x, dist.clamp(1e-5, 5.0)));
                    } else {
                        for &(nx, ne) in &links[x - tree.n] {
                            if nx != p {
                                stack.push((nx, x, dist + tree.edges[ne].length));
                            }
                        }
                    }
                }
                tips.sort_unstable_by_key(|x| x.0);
                groups.push(tips);
            }
        }
        let id_groups: Vec<Vec<usize>> = groups
            .iter()
            .map(|g| g.iter().map(|&(id, _)| id).collect())
            .collect();
        let quartets = crate::signal::sample_quartets_from_groups(&id_groups, e);
        // Lookup tip distance by group position.
        let dist_map: Vec<BTreeMap<usize, f64>> =
            groups.iter().map(|g| g.iter().copied().collect()).collect();

        // Precompute P(t_mid * rate) for each class.
        let p_mids: Vec<Mat<f64>> = classes
            .iter()
            .map(|&(kernel_idx, rate, _)| {
                block
                    .matrix(kernel_idx)
                    .projection(t_mid * rate * block.part_rate)
            })
            .collect();

        let mut sums = [0.0; 3];
        let mut used_quartets = 0usize;
        for q in &quartets {
            let d = [
                dist_map[0][&q[0]],
                dist_map[1][&q[1]],
                dist_map[2][&q[2]],
                dist_map[3][&q[3]],
            ];
            let mut site_l = vec![[0.0; 3]; m];
            for (ci, &(kernel_idx, rate, weight)) in classes.iter().enumerate() {
                let kernel = block.matrix(kernel_idx);
                let pi_k: Vec<f64> = kernel.root.iter().map(|&r| r * r).collect();
                let p_tips = d.map(|len| kernel.projection(len * rate * block.part_rate));
                let pm = &p_mids[ci];
                let mut tip_vec = vec![vec![0.0; states]; 4];
                for j in 0..m {
                    let col = &block.data.columns[j].0;
                    for t in 0..4 {
                        let mask = col[q[t]];
                        let dst = &mut tip_vec[t];
                        dst.fill(0.0);
                        let mut bits = mask;
                        while bits != 0 {
                            let s = bits.trailing_zeros() as usize;
                            for i in 0..states {
                                dst[i] += p_tips[t][(i, s)];
                            }
                            bits &= bits - 1;
                        }
                    }
                    // Three quartet resolutions: (0,1|2,3), (0,2|1,3), (0,3|1,2).
                    let pairings = [([0, 1], [2, 3]), ([0, 2], [1, 3]), ([0, 3], [1, 2])];
                    for (r, ([a1, a2], [b1, b2])) in pairings.into_iter().enumerate() {
                        let mut left = vec![0.0; states];
                        let mut right = vec![0.0; states];
                        for i in 0..states {
                            left[i] = pi_k[i] * tip_vec[a1][i] * tip_vec[a2][i];
                            right[i] = tip_vec[b1][i] * tip_vec[b2][i];
                        }
                        let mut prob = 0.0;
                        for i in 0..states {
                            let li = left[i];
                            if li == 0.0 {
                                continue;
                            }
                            let mut row = 0.0;
                            for k in 0..states {
                                row += pm[(i, k)] * right[k];
                            }
                            prob += li * row;
                        }
                        site_l[j][r] += weight * prob.max(0.0);
                    }
                }
            }
            if let Some(pinv) = block.pinv.filter(|&p| p > 0.0) {
                for j in 0..m {
                    let col = &block.data.columns[j].0;
                    let shared = col[q[0]] & col[q[1]] & col[q[2]] & col[q[3]];
                    if shared != 0 {
                        let mut inv = 0.0;
                        for (i, &p_i) in pi.iter().enumerate() {
                            if shared & (1 << i) != 0 {
                                inv += p_i;
                            }
                        }
                        for slot in &mut site_l[j] {
                            *slot += pinv * inv;
                        }
                    }
                }
            }
            let mut q_sum = [0.0; 3];
            let mut q_weight = 0.0;
            for (j, (col, w)) in block.data.columns.iter().enumerate() {
                let s = [col[q[0]], col[q[1]], col[q[2]], col[q[3]]];
                if !s.iter().all(|b| b.is_power_of_two()) {
                    continue;
                }
                // Exclude constant (4 same) and single-tip autapomorphy (3+1) sites
                // so sCF_L measures topological likelihood signal across informative sites.
                let max_same = (0..4)
                    .map(|i| s.iter().filter(|&&x| x == s[i]).count())
                    .max()
                    .unwrap();
                if max_same >= 3 {
                    continue;
                }
                let l = site_l[j];
                let tot = l[0] + l[1] + l[2];
                if tot > 0.0 {
                    let wf = *w as f64;
                    q_weight += wf;
                    let inv_tot = wf / tot;
                    for r in 0..3 {
                        q_sum[r] += inv_tot * l[r];
                    }
                }
            }
            if q_weight > 0.0 {
                for r in 0..3 {
                    sums[r] += q_sum[r] / q_weight;
                }
                used_quartets += 1;
            }
        }
        let qn = used_quartets.max(1) as f64;
        (e, sums.map(|v| 100.0 * v / qn))
    };

    let results: Vec<_> = if edges.len() > 1 && rayon::current_num_threads() > 1 {
        edges.into_par_iter().map(eval_edge).collect()
    } else {
        edges.into_iter().map(eval_edge).collect()
    };
    results.into_iter().collect()
}

/// Canonical unrooted bipartition on a subset of global taxon IDs `present`:
/// returns the sorted side that does NOT contain `min(present)`.
fn canonical_split_on_subset(side: &[usize], present: &[usize]) -> Vec<usize> {
    let min_id = present[0];
    let has_min = side.binary_search(&min_id).is_ok();
    if has_min {
        let side_set: HashSet<usize> = side.iter().copied().collect();
        present
            .iter()
            .copied()
            .filter(|t| !side_set.contains(t))
            .collect()
    } else {
        let mut out = side.to_vec();
        out.sort_unstable();
        out
    }
}

/// Extract canonical splits of a locus tree whose local tip indices `0..present.len()`
/// correspond to sorted global taxon IDs `present`.
fn locus_tree_splits(tree: &Tree, present: &[usize]) -> HashSet<Vec<usize>> {
    let mut splits = HashSet::new();
    for e in &tree.edges {
        let [u, v] = e.ends;
        if u < tree.n || v < tree.n {
            continue;
        }
        let mut local_leaves = Vec::new();
        tree.leaves(u, v, &mut local_leaves);
        let mut global_side: Vec<usize> = local_leaves.into_iter().map(|i| present[i]).collect();
        global_side.sort_unstable();
        splits.insert(canonical_split_on_subset(&global_side, present));
    }
    splits
}

pub(super) type GcfMap = BTreeMap<usize, ([f64; 4], usize)>;

struct GeneSplits {
    present_set: HashSet<usize>,
    present_sorted: Vec<usize>,
    splits: HashSet<Vec<usize>>,
}

/// Compute Gene Concordance Factors (`gCF`, `gDF1`, `gDF2`, `gDFP`, `gN`; Minh et al., 2020)
/// for every internal branch of `species` given a slice of `(present_global_taxa, locus_tree)` pairs.
pub(super) fn compute_gcf(species: &Tree, gene_trees: &[(Vec<usize>, Tree)]) -> GcfMap {
    let prepped: Vec<GeneSplits> = gene_trees
        .iter()
        .filter(|(present, _)| present.len() >= 4)
        .map(|(present, gt)| GeneSplits {
            present_set: present.iter().copied().collect(),
            present_sorted: present.clone(),
            splits: locus_tree_splits(gt, present),
        })
        .collect();

    let mut out = BTreeMap::new();
    for (edge_idx, e) in species.edges.iter().enumerate() {
        let [u, v] = e.ends;
        if u < species.n || v < species.n {
            continue;
        }
        // Match signal::visit clade grouping: two subtrees on u's side (A, B) and two on v's side (C, D).
        let mut groups = Vec::with_capacity(4);
        for (node, other) in [(u, v), (v, u)] {
            for (child, _) in species.children(node, other) {
                let mut leaves = Vec::new();
                species.leaves(child, node, &mut leaves);
                leaves.sort_unstable();
                groups.push(leaves);
            }
        }
        if groups.len() != 4 {
            continue;
        }
        let (mut gc, mut gd1, mut gd2, mut gdp, mut gn) = (0usize, 0usize, 0usize, 0usize, 0usize);
        for GeneSplits {
            present_set,
            present_sorted,
            splits,
        } in &prepped
        {
            let a_k: Vec<usize> = groups[0]
                .iter()
                .copied()
                .filter(|t| present_set.contains(t))
                .collect();
            let b_k: Vec<usize> = groups[1]
                .iter()
                .copied()
                .filter(|t| present_set.contains(t))
                .collect();
            let c_k: Vec<usize> = groups[2]
                .iter()
                .copied()
                .filter(|t| present_set.contains(t))
                .collect();
            let d_k: Vec<usize> = groups[3]
                .iter()
                .copied()
                .filter(|t| present_set.contains(t))
                .collect();
            if a_k.is_empty() || b_k.is_empty() || c_k.is_empty() || d_k.is_empty() {
                continue;
            }
            gn += 1;
            let mut s0 = a_k.clone();
            s0.extend_from_slice(&b_k);
            s0.sort_unstable();
            if splits.contains(&canonical_split_on_subset(&s0, present_sorted)) {
                gc += 1;
                continue;
            }
            let mut s1 = a_k.clone();
            s1.extend_from_slice(&c_k);
            s1.sort_unstable();
            if splits.contains(&canonical_split_on_subset(&s1, present_sorted)) {
                gd1 += 1;
                continue;
            }
            let mut s2 = a_k;
            s2.extend_from_slice(&d_k);
            s2.sort_unstable();
            if splits.contains(&canonical_split_on_subset(&s2, present_sorted)) {
                gd2 += 1;
                continue;
            }
            gdp += 1;
        }
        let vals = if gn > 0 {
            let f = 100.0 / gn as f64;
            [
                gc as f64 * f,
                gd1 as f64 * f,
                gd2 as f64 * f,
                gdp as f64 * f,
            ]
        } else {
            [0.0; 4]
        };
        out.insert(edge_idx, (vals, gn));
    }
    out
}

/// Fit one ML gene tree per partition (excluding taxa that are 100% gaps/missing in that locus),
/// write `<prefix>.loci.treefile`, and compute exact `gCF / gDF1 / gDF2 / gDFP / gN`.
pub(super) fn fit_locus_trees_and_gcf(
    a: &Alignment,
    loci: &[Part],
    species: &Tree,
    aa: bool,
    loci_path: &str,
) -> Result<(GcfMap, usize), String> {
    let states = if aa { 20usize } else { 4usize };
    let full_mask = if aa { (1u32 << 20) - 1 } else { 15u32 };
    let fit_one = |part: &Part| -> Result<Option<(Vec<usize>, Tree, String)>, String> {
        let present: Vec<usize> = (0..a.names.len())
            .filter(|&t| part.sites.iter().any(|&s| a.rows[t][s] != full_mask))
            .collect();
        if present.len() < 4 || part.sites.is_empty() {
            return Ok(None);
        }
        let mut counts = BTreeMap::new();
        for &s in &part.sites {
            let col: Vec<u32> = present.iter().map(|&t| a.rows[t][s]).collect();
            *counts.entry(col).or_insert(0) += 1;
        }
        let data = Patterns {
            columns: counts.into_iter().collect(),
            n: present.len(),
        };
        let model = if auto_criterion(&part.model).is_some() {
            if aa {
                "LG+G4"
            } else {
                "GTR+G4"
            }
        } else {
            part.model.as_str()
        };
        let mut block = Block::new(model, data);
        let mut t = block.data.start_states(states);
        let mut score = f64::NEG_INFINITY;
        for pass in 0..8 {
            let old = score;
            block.update(&t);
            score = sweep(&mut t, std::slice::from_ref(&block));
            if let Some(better) = nni(&t, std::slice::from_ref(&block), &mut score) {
                t = better;
            }
            if pass > 0 && score - old < 1e-5 {
                break;
            }
        }
        sweep(&mut t, std::slice::from_ref(&block));
        let local_names: Vec<String> = present.iter().map(|&i| a.names[i].clone()).collect();
        let nwk = t.newick(&local_names, &Supports::new(), 0);
        Ok(Some((present, t, nwk)))
    };

    let fitted: Vec<Option<(Vec<usize>, Tree, String)>> =
        if loci.len() > 1 && rayon::current_num_threads() > 1 {
            loci.par_iter()
                .map(fit_one)
                .collect::<Result<Vec<_>, _>>()?
        } else {
            loci.iter().map(fit_one).collect::<Result<Vec<_>, _>>()?
        };

    let mut gene_trees = Vec::new();
    let mut nwk_buf = String::new();
    for item in fitted.into_iter().flatten() {
        let (present, gt, nwk) = item;
        writeln!(nwk_buf, "{nwk}").unwrap();
        gene_trees.push((present, gt));
    }
    fs::write(loci_path, nwk_buf).map_err(|e| format!("failed to write {loci_path}: {e}"))?;
    let count = gene_trees.len();
    let gcf = compute_gcf(species, &gene_trees);
    Ok((gcf, count))
}

/// Empirical Bayes marginal Ancestral Sequence Reconstruction (Yang, Kumar & Nei, 1995)
/// in O(n) per rate/profile class via postorder + preorder message passing.
/// Returns `post[u - n][pat_idx][state]` normalized to sum to 1.0 for every internal node `u`.
pub(super) fn compute_asr_block(tree: &Tree, block: &Block) -> Vec<Vec<Vec<f64>>> {
    let n = tree.n;
    let n_internal = n.saturating_sub(2);
    let m = block.data.columns.len();
    let n_states = block.pi.len();
    if n_internal == 0 || m == 0 {
        return Vec::new();
    }
    let links = adjacency(tree);
    let rate_classes = block.rate_classes();
    let part_rate = block.part_rate;
    let pinv = block.pinv.unwrap_or(0.0);

    // Per-class node marginal tables: for each class c, returns
    // `node_vec[u - n][j]` (rescaled state vector) and `node_scale[u - n][j]` (log scale).
    type ClassNodeResult = (Vec<Vec<Vec<f64>>>, Vec<Vec<f64>>);

    let eval_class = |&(kernel_idx, rate, weight): &(usize, f64, f64)| -> ClassNodeResult {
        let kernel = block.matrix(kernel_idx);
        let pi_k: Vec<f64> = kernel.root.iter().map(|&r| r * r).collect();
        let eff_rate = rate * part_rate;
        let log_w = weight.ln();
        let mats: Vec<Mat<f64>> = tree
            .edges
            .iter()
            .map(|e| kernel.projection(e.length * eff_rate))
            .collect();
        let n_slots = tree.edges.len() * 2;
        // slot = 2*e + (ends[1] == v) stores projected message P(t_e * r) * L[v <- u] and its log scale.
        let mut proj_vals: Vec<Option<Mat<f64>>> = vec![None; n_slots];
        let mut proj_scales: Vec<Vec<f64>> = vec![Vec::new(); n_slots];

        let project_tip = |tip: usize, p: &Mat<f64>| -> Mat<f64> {
            let mut out = Mat::<f64>::zeros(n_states, m);
            for (j, (col, _)) in block.data.columns.iter().enumerate() {
                let mut bits = col[tip] & ((1u32 << n_states) - 1);
                if bits.is_power_of_two() {
                    let s = bits.trailing_zeros() as usize;
                    for i in 0..n_states {
                        out[(i, j)] = p[(i, s)];
                    }
                } else {
                    while bits != 0 {
                        let s = bits.trailing_zeros() as usize;
                        bits &= bits - 1;
                        for i in 0..n_states {
                            out[(i, j)] += p[(i, s)];
                        }
                    }
                }
            }
            out
        };

        let combine_and_project = |v1: usize,
                                   s1: usize,
                                   v2: usize,
                                   s2: usize,
                                   edge_out: usize,
                                   pvals: &[Option<Mat<f64>>],
                                   pscales: &[Vec<f64>]|
         -> (Mat<f64>, Vec<f64>) {
            let m1 = pvals[s1].as_ref().unwrap();
            let m2 = pvals[s2].as_ref().unwrap();
            let mut raw = Mat::<f64>::zeros(n_states, m);
            let mut scale = vec![0.0; m];
            for j in 0..m {
                let mut sc = 0.0;
                if v1 >= n {
                    sc += pscales[s1][j];
                }
                if v2 >= n {
                    sc += pscales[s2][j];
                }
                let mut mx = 0.0_f64;
                for i in 0..n_states {
                    let val = m1[(i, j)] * m2[(i, j)];
                    raw[(i, j)] = val;
                    if val > mx {
                        mx = val;
                    }
                }
                if mx > 0.0 {
                    let inv = 1.0 / mx;
                    for i in 0..n_states {
                        raw[(i, j)] *= inv;
                    }
                    sc += mx.ln();
                }
                scale[j] = sc;
            }
            let projected = &mats[edge_out] * &raw;
            (projected, scale)
        };

        type CombineFn<'a> = &'a dyn Fn(
            usize,
            usize,
            usize,
            usize,
            usize,
            &[Option<Mat<f64>>],
            &[Vec<f64>],
        ) -> (Mat<f64>, Vec<f64>);

        // Pass 1 (postorder): compute projected messages toward root = n.
        #[allow(clippy::too_many_arguments)]
        fn postorder(
            tree: &Tree,
            links: &[[(usize, usize); 3]],
            mats: &[Mat<f64>],
            project_tip: &dyn Fn(usize, &Mat<f64>) -> Mat<f64>,
            combine: CombineFn<'_>,
            pvals: &mut [Option<Mat<f64>>],
            pscales: &mut [Vec<f64>],
            u: usize,
            parent: usize,
            parent_edge: usize,
        ) {
            if u < tree.n {
                let dst = 2 * parent_edge + usize::from(tree.edges[parent_edge].ends[1] == u);
                pvals[dst] = Some(project_tip(u, &mats[parent_edge]));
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
                postorder(
                    tree,
                    links,
                    mats,
                    project_tip,
                    combine,
                    pvals,
                    pscales,
                    v,
                    u,
                    e,
                );
            }
            if parent != usize::MAX {
                let [(v1, e1), (v2, e2)] = [kids[0], kids[1]];
                let s1 = 2 * e1 + usize::from(tree.edges[e1].ends[1] == v1);
                let s2 = 2 * e2 + usize::from(tree.edges[e2].ends[1] == v2);
                let (proj, sc) = combine(v1, s1, v2, s2, parent_edge, pvals, pscales);
                let dst = 2 * parent_edge + usize::from(tree.edges[parent_edge].ends[1] == u);
                pvals[dst] = Some(proj);
                pscales[dst] = sc;
            }
        }

        // Pass 2 (preorder): compute projected messages away from root = n.
        #[allow(clippy::too_many_arguments)]
        fn preorder(
            tree: &Tree,
            links: &[[(usize, usize); 3]],
            combine: CombineFn<'_>,
            pvals: &mut [Option<Mat<f64>>],
            pscales: &mut [Vec<f64>],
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
                let (proj, sc) = combine(v1, s1, v2, s2, ec, pvals, pscales);
                let dst = 2 * ec + usize::from(tree.edges[ec].ends[1] == u);
                pvals[dst] = Some(proj);
                pscales[dst] = sc;
                preorder(tree, links, combine, pvals, pscales, c, u);
            }
        }

        postorder(
            tree,
            &links,
            &mats,
            &project_tip,
            &combine_and_project,
            &mut proj_vals,
            &mut proj_scales,
            n,
            usize::MAX,
            0,
        );
        preorder(
            tree,
            &links,
            &combine_and_project,
            &mut proj_vals,
            &mut proj_scales,
            n,
            usize::MAX,
        );

        // Combine all 3 incident projected messages + pi_k at each internal node u.
        let mut node_vecs = Vec::with_capacity(n_internal);
        let mut node_scales = Vec::with_capacity(n_internal);
        for u in n..(2 * n - 2) {
            let nbrs = links[u - n];
            let s0 = 2 * nbrs[0].1 + usize::from(tree.edges[nbrs[0].1].ends[1] == nbrs[0].0);
            let s1 = 2 * nbrs[1].1 + usize::from(tree.edges[nbrs[1].1].ends[1] == nbrs[1].0);
            let s2 = 2 * nbrs[2].1 + usize::from(tree.edges[nbrs[2].1].ends[1] == nbrs[2].0);
            let m0 = proj_vals[s0].as_ref().unwrap();
            let m1 = proj_vals[s1].as_ref().unwrap();
            let m2 = proj_vals[s2].as_ref().unwrap();
            let mut vecs = Vec::with_capacity(m);
            let mut scales = Vec::with_capacity(m);
            for j in 0..m {
                let mut sc = log_w;
                if nbrs[0].0 >= n {
                    sc += proj_scales[s0][j];
                }
                if nbrs[1].0 >= n {
                    sc += proj_scales[s1][j];
                }
                if nbrs[2].0 >= n {
                    sc += proj_scales[s2][j];
                }
                let mut v = vec![0.0; n_states];
                let mut mx = 0.0_f64;
                for i in 0..n_states {
                    let val = pi_k[i] * m0[(i, j)] * m1[(i, j)] * m2[(i, j)];
                    v[i] = val;
                    if val > mx {
                        mx = val;
                    }
                }
                if mx > 0.0 {
                    let inv = 1.0 / mx;
                    for x in &mut v {
                        *x *= inv;
                    }
                    sc += mx.ln();
                } else {
                    sc = f64::NEG_INFINITY;
                }
                vecs.push(v);
                scales.push(sc);
            }
            node_vecs.push(vecs);
            node_scales.push(scales);
        }
        (node_vecs, node_scales)
    };

    let class_results: Vec<ClassNodeResult> =
        if rate_classes.len() > 1 && rayon::current_num_threads() > 1 {
            rate_classes.par_iter().map(eval_class).collect()
        } else {
            rate_classes.iter().map(eval_class).collect()
        };

    // Marginalize across rate/profile classes + optional invariant (+I) class.
    let all_bits = (1u32 << n_states) - 1;
    let shared_masks: Vec<u32> = if pinv > 0.0 {
        block
            .data
            .columns
            .iter()
            .map(|(col, _)| col.iter().fold(all_bits, |acc, &x| acc & x))
            .collect()
    } else {
        Vec::new()
    };
    let log_pinv = if pinv > 0.0 {
        pinv.ln()
    } else {
        f64::NEG_INFINITY
    };

    let mut post = vec![vec![vec![0.0; n_states]; m]; n_internal];
    for u_idx in 0..n_internal {
        for j in 0..m {
            let mut max_sc = f64::NEG_INFINITY;
            for (_, scales) in &class_results {
                max_sc = max_sc.max(scales[u_idx][j]);
            }
            if pinv > 0.0 && shared_masks[j] != 0 {
                max_sc = max_sc.max(log_pinv);
            }
            let dst = &mut post[u_idx][j];
            if max_sc.is_finite() {
                for (vecs, scales) in &class_results {
                    let sc = scales[u_idx][j];
                    if sc.is_finite() {
                        let factor = (sc - max_sc).exp();
                        for (d, &v) in dst.iter_mut().zip(&vecs[u_idx][j]) {
                            *d += factor * v;
                        }
                    }
                }
                if pinv > 0.0 && shared_masks[j] != 0 {
                    let factor = (log_pinv - max_sc).exp();
                    let mask = shared_masks[j];
                    for (i, d) in dst.iter_mut().enumerate() {
                        if mask & (1u32 << i) != 0 {
                            *d += factor * block.pi[i];
                        }
                    }
                }
            }
            let total: f64 = dst.iter().sum();
            if total > 0.0 && total.is_finite() {
                let inv = 1.0 / total;
                for d in dst.iter_mut() {
                    *d *= inv;
                }
            } else {
                let uniform = 1.0 / n_states as f64;
                dst.fill(uniform);
            }
        }
    }
    post
}

/// Write IQ-TREE-compatible `<prefix>.state`, `<prefix>.asr.fa`, and `<prefix>.asr.treefile`.
pub(super) fn write_asr(
    prefix: &str,
    a: &Alignment,
    parts: &[Part],
    blocks: &[Block],
    tree: &Tree,
    aa: bool,
) -> io::Result<usize> {
    let n_internal = tree.n.saturating_sub(2);
    if n_internal == 0 {
        return Ok(0);
    }
    let alphabet: Vec<char> = if aa {
        crate::data::AMINO.chars().collect()
    } else {
        vec!['A', 'C', 'G', 'T']
    };
    let n_states = alphabet.len();
    let total_sites = a.rows[0].len();
    let node_names: Vec<String> = (1..=n_internal).map(|i| format!("Node{i}")).collect();

    // Map every site in [0..total_sites) to its partition and pattern posterior vector.
    let mut site_post: Vec<Vec<Vec<f64>>> =
        vec![vec![vec![0.0; n_states]; total_sites]; n_internal];
    for (part, block) in parts.iter().zip(blocks) {
        let post = compute_asr_block(tree, block);
        let mut col_to_pat: BTreeMap<&[u32], usize> = BTreeMap::new();
        for (pat_idx, (col, _)) in block.data.columns.iter().enumerate() {
            col_to_pat.insert(col.as_slice(), pat_idx);
        }
        let mut col_buf = vec![0u32; a.names.len()];
        for &site in &part.sites {
            for (t, row) in a.rows.iter().enumerate() {
                col_buf[t] = row[site];
            }
            if let Some(&pat_idx) = col_to_pat.get(col_buf.as_slice()) {
                for u_idx in 0..n_internal {
                    site_post[u_idx][site].clone_from(&post[u_idx][pat_idx]);
                }
            }
        }
    }

    // 1. Write <prefix>.asr.treefile with Node1..Node{n-2} internal node labels.
    let asr_nwk = tree.newick_named_nodes(&a.names, &node_names);
    fs::write(format!("{prefix}.asr.treefile"), asr_nwk)?;

    // 2. Write <prefix>.state (IQ-TREE 2 format) and <prefix>.asr.fa.
    use std::io::Write as IoWrite;
    let mut state_out = std::io::BufWriter::new(fs::File::create(format!("{prefix}.state"))?);
    let mut fasta_out = std::io::BufWriter::new(fs::File::create(format!("{prefix}.asr.fa"))?);
    write!(state_out, "Node\tSite\tState")?;
    for &ch in &alphabet {
        write!(state_out, "\tp_{ch}")?;
    }
    writeln!(state_out)?;

    for (u_idx, node_name) in node_names.iter().enumerate() {
        writeln!(fasta_out, ">{node_name}")?;
        let mut seq = String::with_capacity(total_sites);
        for (site, probs) in site_post[u_idx].iter().enumerate() {
            let best_s = probs
                .iter()
                .enumerate()
                .max_by(|x, y| x.1.total_cmp(y.1))
                .map(|(i, _)| i)
                .unwrap_or(0);
            let ch = alphabet[best_s];
            seq.push(ch);
            write!(state_out, "{node_name}\t{}\t{ch}", site + 1)?;
            for &p in probs {
                write!(state_out, "\t{p:.5}")?;
            }
            writeln!(state_out)?;
        }
        writeln!(fasta_out, "{seq}")?;
    }
    state_out.flush()?;
    fasta_out.flush()?;
    Ok(n_internal)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn composition_test_flags_biased_taxon() {
        let a = Alignment::parse(
            ">a\nACGTACGTACGTACGTACGTACGTACGTACGT\n\
             >b\nACGTACGTACGTACGTACGTACGTACGTACGT\n\
             >c\nACGTACGTACGTACGTACGTACGTACGTACGT\n\
             >biased\nGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG\n",
        )
        .unwrap();
        let path = std::env::temp_dir().join("phyrust_comp_test.tsv");
        let failed = write_composition(path.to_str().unwrap(), &a, 4).unwrap();
        let text = fs::read_to_string(&path).unwrap();
        let _ = fs::remove_file(&path);
        assert_eq!(failed, 1, "{text}");
        assert!(text.contains("biased\t32\t") && text.contains("\tfailed"));
    }

    #[test]
    fn scfl_prefers_true_quartet_resolution() {
        let a = Alignment::read(
            ">a\nAAAAAAAAAA\n>b\nAAAAAAAAAA\n>c\nCCCCCCCCCC\n>d\nCCCCCCCCCC\n",
            true,
        )
        .unwrap();
        let b = Block::new("LG", a.patterns(0));
        let mut t = b.data.start_states(20);
        sweep(&mut t, std::slice::from_ref(&b));
        let scores = scf_likelihood(&t, &b);
        let &[cf, d1, d2] = scores.values().next().unwrap();
        assert!(cf > 95.0 && cf > d1 && cf > d2, "{cf} {d1} {d2}");
        assert!((cf + d1 + d2 - 100.0).abs() < 1e-6);
    }

    #[test]
    fn gcf_counts_concordance_discordance_and_missing_taxa() {
        // Species tree on 4 taxa: (0,1)|(2,3).
        let sp_a = Alignment::parse(">a\nAAAA\n>b\nAAAA\n>c\nCCCC\n>d\nCCCC\n").unwrap();
        let species = sp_a.patterns(0).start();
        let alt1 = Alignment::parse(">a\nAAAA\n>b\nCCCC\n>c\nAAAA\n>d\nCCCC\n")
            .unwrap()
            .patterns(0)
            .start();
        let alt2 = Alignment::parse(">a\nAAAA\n>b\nCCCC\n>c\nCCCC\n>d\nAAAA\n")
            .unwrap()
            .patterns(0)
            .start();
        let all4 = vec![0, 1, 2, 3];
        // 2 concordant + 1 alt1 + 1 alt2 + 1 missing-taxon (3 taxa -> indecisive, ignored).
        let gene_trees = vec![
            (all4.clone(), species.clone()),
            (all4.clone(), species.clone()),
            (all4.clone(), alt1),
            (all4, alt2),
            (vec![0, 1, 2], species.clone()),
        ];
        let gcf = compute_gcf(&species, &gene_trees);
        assert_eq!(gcf.len(), 1);
        let &(vals, gn) = gcf.values().next().unwrap();
        assert_eq!(gn, 4);
        assert!((vals[0] - 50.0).abs() < 1e-9, "gCF={}", vals[0]);
        assert!((vals[1] - 25.0).abs() < 1e-9, "gDF1={}", vals[1]);
        assert!((vals[2] - 25.0).abs() < 1e-9, "gDF2={}", vals[2]);
        assert!((vals[3] - 0.0).abs() < 1e-9, "gDFP={}", vals[3]);
    }

    #[test]
    fn asr_recovers_conserved_and_clade_specific_ancestral_states() {
        // 4 taxa ((a,b),(c,d)):
        // site 0: A,A,A,A -> both internal nodes must be A (> 0.99)
        // site 1: A,A,G,G -> (a,b) ancestor ~ A, (c,d) ancestor ~ G
        let a = Alignment::parse(">a\nAAACCCTTT\n>b\nAAACCCTTT\n>c\nAGGCCCTTT\n>d\nAGGCCCTTT\n")
            .unwrap();
        let data = a.patterns(0);
        let block = Block::new("JC69+G4", data.clone());
        let mut t = data.start();
        sweep(&mut t, std::slice::from_ref(&block));
        let post = compute_asr_block(&t, &block);
        assert_eq!(post.len(), 2);
        // Every node/pattern posterior must sum to 1.0.
        for node_p in &post {
            for pat_p in node_p {
                let s: f64 = pat_p.iter().sum();
                assert!((s - 1.0).abs() < 1e-10, "sum={s}");
            }
        }
        // Check end-to-end file output.
        let tmp = std::env::temp_dir().join("phyrust_asr_unit");
        let pfx = tmp.to_str().unwrap();
        let parts = vec![Part {
            name: "all".into(),
            model: "JC69+G4".into(),
            sites: (0..9).collect(),
        }];
        let n_nodes = write_asr(pfx, &a, &parts, std::slice::from_ref(&block), &t, false).unwrap();
        assert_eq!(n_nodes, 2);
        let fa = fs::read_to_string(format!("{pfx}.asr.fa")).unwrap();
        let st = fs::read_to_string(format!("{pfx}.state")).unwrap();
        let tr = fs::read_to_string(format!("{pfx}.asr.treefile")).unwrap();
        for ext in [".asr.fa", ".state", ".asr.treefile"] {
            let _ = fs::remove_file(format!("{pfx}{ext}"));
        }
        assert!(fa.contains(">Node1") && fa.contains(">Node2"));
        assert!(st.starts_with("Node\tSite\tState\tp_A\tp_C\tp_G\tp_T\n"));
        assert!(tr.contains("Node1") && tr.contains("Node2"));
        // One node should reconstruct AAACCCTTT and the other AGGCCCTTT.
        assert!(fa.contains("AAACCCTTT") && fa.contains("AGGCCCTTT"), "{fa}");
    }

    #[test]
    fn au_test_accepts_best_tree_and_rejects_strongly_wrong_tree() {
        // 3 trees across 40 sites:
        // tree 0 is clearly best on 35/40 sites, tree 1 is close-ish on 5 sites, tree 2 is strictly worse.
        let mut s0 = Vec::with_capacity(40);
        let mut s1 = Vec::with_capacity(40);
        let mut s2 = Vec::with_capacity(40);
        for i in 0..40 {
            if i < 32 {
                s0.push(-1.0);
                s1.push(-1.35);
                s2.push(-2.5);
            } else {
                s0.push(-1.4);
                s1.push(-1.0);
                s2.push(-2.5);
            }
        }
        let weights = vec![1usize; 40];
        let au = compute_au_pvalues(&[s0, s1, s2], &weights, 5000);
        assert!(au[0] > 0.90, "expected best tree p_AU > 0.90, got {au:?}");
        assert!(
            au[1] < 0.15,
            "expected weaker alt tree p_AU < 0.15, got {au:?}"
        );
        assert!(
            au[2] < 0.01,
            "expected clearly wrong tree p_AU < 0.01, got {au:?}"
        );
    }
}
