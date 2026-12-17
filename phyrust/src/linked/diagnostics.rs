//! Built-in phylogenetic diagnostics:
//! - Compositional homogeneity chi-square test per taxon
//! - RELL topology tests (KH, SH, ELW) across distinct candidate topologies
//! - Likelihood-based site concordance factors (sCF_L, Mo et al., 2023)
use super::*;
use statrs::distribution::{ChiSquared, ContinuousCDF};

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

/// RELL topology tests (KH, SH, ELW) across distinct finalist topologies.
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
    let mut tsv = std::io::BufWriter::new(fs::File::create(path)?);
    use std::io::Write as IoWrite;
    writeln!(tsv, "rank\tlnL\tdeltaL\tp_KH\tp_SH\tc_ELW")?;
    for t in 0..k {
        writeln!(
            tsv,
            "{}\t{:.10}\t{:.6}\t{:.4}\t{:.4}\t{:.4}",
            t + 1,
            totals[t],
            deltas[t],
            p_kh[t] as f64 / replicates as f64,
            p_sh[t] as f64 / replicates as f64,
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
}
