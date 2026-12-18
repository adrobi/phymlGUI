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
}
