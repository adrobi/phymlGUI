//! Fast branch support methods: aBayes, SH-aLRT (RELL), and TBE (Transfer Bootstrap Expectation).
use super::*;

/// Transfer Bootstrap Expectation (Lemoine et al., 2018, Nature 556:452-456).
/// Returns support in [0, 100] keyed by each internal edge's canonical split.
pub(crate) fn tbe(reference: &Tree, boot_trees: &[Tree]) -> BTreeMap<Vec<usize>, f64> {
    let n = reference.n;
    if boot_trees.is_empty() || n < 4 {
        return BTreeMap::new();
    }
    // Precompute rooted post-order traversal for each bootstrap tree once.
    struct RootedBoot {
        order: Vec<usize>,
        children: Vec<[(usize, bool); 2]>, // only for internal nodes >= n
    }
    let rooted: Vec<RootedBoot> = boot_trees
        .iter()
        .map(|bt| {
            let links = adjacency(bt);
            let root = bt.children(0, usize::MAX).next().unwrap().0;
            let mut parent = vec![usize::MAX; 2 * n - 2];
            parent[root] = 0;
            let mut bfs = vec![root];
            let mut children = vec![[(0, false); 2]; n - 2];
            let mut i = 0;
            while i < bfs.len() {
                let u = bfs[i];
                if u >= n {
                    let mut idx = 0;
                    for &(v, _) in &links[u - n] {
                        if v != parent[u] {
                            parent[v] = u;
                            children[u - n][idx] = (v, true);
                            idx += 1;
                            bfs.push(v);
                        }
                    }
                }
                i += 1;
            }
            bfs.reverse(); // post-order: children before parents
            RootedBoot {
                order: bfs,
                children,
            }
        })
        .collect();

    let mut out = BTreeMap::new();
    let mut in_light = vec![false; n];
    let mut sub_size = vec![0usize; 2 * n - 2];
    let mut sub_hits = vec![0usize; 2 * n - 2];

    for split in reference.splits() {
        let p = if split.len() * 2 <= n {
            in_light.fill(false);
            for &id in &split {
                in_light[id] = true;
            }
            split.len()
        } else {
            in_light.fill(true);
            for &id in &split {
                in_light[id] = false;
            }
            n - split.len()
        };
        if p <= 1 {
            out.insert(split, 100.0);
            continue;
        }
        let mut dist_sum = 0.0;
        for rb in &rooted {
            let mut best = p - 1;
            for &u in &rb.order {
                let (c, k) = if u < n {
                    (1, usize::from(in_light[u]))
                } else {
                    let [(a, _), (b, _)] = rb.children[u - n];
                    (sub_size[a] + sub_size[b], sub_hits[a] + sub_hits[b])
                };
                sub_size[u] = c;
                sub_hits[u] = k;
                let d1 = (p - k) + (c - k);
                let d2 = k + (n - p - (c - k));
                best = best.min(d1.min(d2));
                if best == 0 {
                    break;
                }
            }
            dist_sum += best as f64;
        }
        let mean_dist = dist_sum / boot_trees.len() as f64;
        let support = 100.0 * (1.0 - mean_dist / (p - 1) as f64).clamp(0.0, 1.0);
        out.insert(split, support);
    }
    out
}

/// Approximate Bayes posterior probability (Anisimova et al., 2011) in [0, 1] per internal split.
pub(super) fn abayes(tree: &Tree, blocks: &[Block]) -> BTreeMap<Vec<usize>, f64> {
    let edges = dfs_internal_edges(tree);
    if edges.is_empty() {
        return BTreeMap::new();
    }
    let available = cache_budget_mib(2) as u128 * 1024 * 1024 / blocks[0].concurrent_starts as u128;
    let workers = ranking_workers(blocks, usize::MAX)
        .min((available / cache_bytes(blocks).max(1)).max(1) as usize)
        .min(edges.len());
    let span = edges.len().div_ceil(workers);
    let run = |chunk: &[usize]| {
        let mut caches = cache(blocks, workers);
        let mut res = Vec::with_capacity(chunk.len());
        for &e in chunk {
            let mut base = tree.clone();
            let l0 = optimize(&mut base, blocks, e, &mut caches);
            let mut alts = [f64::NEG_INFINITY; 2];
            for (k, (mut trial, _)) in tree.around(e).into_iter().enumerate() {
                alts[k] = optimize(&mut trial, blocks, e, &mut caches);
            }
            let mx = l0.max(alts[0]).max(alts[1]);
            let p0 = if mx.is_finite() {
                let e0 = (l0 - mx).exp();
                let e1 = (alts[0] - mx).exp();
                let e2 = (alts[1] - mx).exp();
                e0 / (e0 + e1 + e2)
            } else {
                1.0 / 3.0
            };
            res.push((e, p0));
        }
        res
    };
    let pairs: Vec<_> = if workers == 1 {
        run(&edges)
    } else {
        edges.par_chunks(span).flat_map(run).collect()
    };
    let mut out = BTreeMap::new();
    for (e, prob) in pairs {
        let [u, v] = tree.edges[e].ends;
        let mut ids = Vec::new();
        tree.leaves(u, v, &mut ids);
        ids.sort_unstable();
        let split = if ids[0] == 0 {
            ids
        } else {
            (0..tree.n)
                .filter(|x| ids.binary_search(x).is_err())
                .collect()
        };
        out.insert(split, prob);
    }
    out
}

/// Draw `replicates` exact multinomial RELL pattern-weight vectors from `weights`.
pub(super) fn rell_weights(weights: &[usize], replicates: usize, seed: u64) -> Vec<Vec<u32>> {
    let total_sites: usize = weights.iter().sum();
    let m = weights.len();
    let mut site_to_pat = Vec::with_capacity(total_sites);
    for (p, &w) in weights.iter().enumerate() {
        site_to_pat.extend(std::iter::repeat_n(p as u32, w));
    }
    let mut rng = StdRng::seed_from_u64(seed);
    let mut out = Vec::with_capacity(replicates);
    for _ in 0..replicates {
        let mut counts = vec![0u32; m];
        for _ in 0..total_sites {
            let pat = site_to_pat[rng.gen_range(0..total_sites)] as usize;
            counts[pat] += 1;
        }
        out.push(counts);
    }
    out
}

/// SH-like aLRT support (Guindon et al., 2010) via RELL in [0, 100] per internal split.
pub(super) fn sh_alrt(
    tree: &Tree,
    blocks: &[Block],
    replicates: usize,
) -> BTreeMap<Vec<usize>, f64> {
    let edges = dfs_internal_edges(tree);
    if edges.is_empty() {
        return BTreeMap::new();
    }
    let weights: Vec<usize> = blocks
        .iter()
        .flat_map(|b| b.data.columns.iter().map(|(_, w)| *w))
        .collect();
    let rell = rell_weights(&weights, replicates, 0xA147_2026);
    let available = cache_budget_mib(2) as u128 * 1024 * 1024 / blocks[0].concurrent_starts as u128;
    let workers = ranking_workers(blocks, usize::MAX)
        .min((available / cache_bytes(blocks).max(1)).max(1) as usize)
        .min(edges.len());
    let span = edges.len().div_ceil(workers);

    let eval_edge_sites = |t: &mut Tree, e: usize, caches: &mut [BlockCache]| -> (f64, Vec<f64>) {
        let score = optimize(t, blocks, e, caches);
        let links = adjacency(t);
        let mut site_ll = Vec::with_capacity(weights.len());
        for (b, c) in blocks.iter().zip(caches.iter_mut()) {
            let terms = b.terms_with_links(t, &links, e, c);
            site_ll.extend(b.site_log_likes(&terms, t.edges[e].length));
        }
        (score, site_ll)
    };

    let run = |chunk: &[usize]| {
        let mut caches = cache(blocks, workers);
        let mut res = Vec::with_capacity(chunk.len());
        for &e in chunk {
            let mut base = tree.clone();
            let (l0, ll0) = eval_edge_sites(&mut base, e, &mut caches);
            let mut alts = tree.around(e);
            let (l1, ll1) = eval_edge_sites(&mut alts[0].0, e, &mut caches);
            let (l2, ll2) = eval_edge_sites(&mut alts[1].0, e, &mut caches);
            let delta_obs = l0 - l1.max(l2);
            let support = if !delta_obs.is_finite() || delta_obs <= 0.0 {
                0.0
            } else {
                let d1: Vec<f64> = ll1.iter().zip(&ll0).map(|(a, b)| a - b).collect();
                let d2: Vec<f64> = ll2.iter().zip(&ll0).map(|(a, b)| a - b).collect();
                let mut s1 = Vec::with_capacity(replicates);
                let mut s2 = Vec::with_capacity(replicates);
                let (mut sum1, mut sum2) = (0.0, 0.0);
                for w in &rell {
                    let (mut v1, mut v2) = (0.0, 0.0);
                    for ((&c, &x1), &x2) in w.iter().zip(&d1).zip(&d2) {
                        if c > 0 {
                            let cf = c as f64;
                            v1 += cf * x1;
                            v2 += cf * x2;
                        }
                    }
                    s1.push(v1);
                    s2.push(v2);
                    sum1 += v1;
                    sum2 += v2;
                }
                let mean1 = sum1 / replicates as f64;
                let mean2 = sum2 / replicates as f64;
                let pass = s1
                    .iter()
                    .zip(&s2)
                    .filter(|(&v1, &v2)| {
                        let null_stat = 0.0_f64.max(v1 - mean1).max(v2 - mean2);
                        delta_obs > null_stat
                    })
                    .count();
                100.0 * pass as f64 / replicates as f64
            };
            res.push((e, support));
        }
        res
    };

    let pairs: Vec<_> = if workers == 1 {
        run(&edges)
    } else {
        edges.par_chunks(span).flat_map(run).collect()
    };
    let mut out = BTreeMap::new();
    for (e, sup) in pairs {
        let [u, v] = tree.edges[e].ends;
        let mut ids = Vec::new();
        tree.leaves(u, v, &mut ids);
        ids.sort_unstable();
        let split = if ids[0] == 0 {
            ids
        } else {
            (0..tree.n)
                .filter(|x| ids.binary_search(x).is_err())
                .collect()
        };
        out.insert(split, sup);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tbe_recovers_clade_despite_rogue_taxon() {
        // 8 taxa: clade {0,1,2,3} vs {4,5,6,7}.
        // In every bootstrap replicate, rogue taxon 3 moves across into {4,5,6,7}:
        // FBP for {0,1,2,3} is 0%, while TBE = 1 - 1/(4-1) = 66.67%.
        let n = 8;
        let mut d = vec![vec![1.0; n]; n];
        for (i, row) in d.iter_mut().enumerate() {
            row[i] = 0.0;
            for (j, cell) in row.iter_mut().enumerate() {
                if i != j && (i < 4) == (j < 4) {
                    *cell = 0.1;
                }
            }
        }
        let reference = Tree::nj(d);
        assert!(reference.splits().contains(&vec![0, 1, 2, 3]));

        // Construct bootstrap tree where taxon 3 sits in the other half.
        let mut d_boot = vec![vec![1.0; n]; n];
        for (i, row) in d_boot.iter_mut().enumerate() {
            row[i] = 0.0;
            for (j, cell) in row.iter_mut().enumerate() {
                if i != j && (i < 3) == (j < 3) {
                    *cell = 0.1;
                }
            }
        }
        let boot = Tree::nj(d_boot);
        assert!(!boot.splits().contains(&vec![0, 1, 2, 3]));
        let scores = tbe(&reference, &[boot.clone(), boot]);
        let val = scores[&vec![0, 1, 2, 3]];
        assert!(
            (val - 200.0 / 3.0).abs() < 1e-9,
            "expected 66.67, got {val}"
        );
    }

    #[test]
    fn abayes_and_shalrt_support_strong_signal_and_penalize_ambiguity() {
        let strong = Alignment::read(
            ">a\nAAAAAAAAAAAAAAAAAAAA\n>b\nAAAAAAAAAAAAAAAAAAAA\n>c\nCCCCCCCCCCCCCCCCCCCC\n>d\nCCCCCCCCCCCCCCCCCCCC\n",
            true,
        )
        .unwrap();
        let b = [Block::new("LG", strong.patterns(0))];
        let mut t = b[0].data.start_states(20);
        sweep(&mut t, &b);
        let ab = abayes(&t, &b);
        let sh = sh_alrt(&t, &b, 200);
        assert!(ab.values().all(|&p| p > 0.99));
        assert!(sh.values().all(|&s| s > 95.0));

        // Identical sequences => completely uninformative => aBayes = 1/3, SH-aLRT = 0.
        let flat = Alignment::read(">a\nAAAA\n>b\nAAAA\n>c\nAAAA\n>d\nAAAA\n", true).unwrap();
        let bf = [Block::new("LG", flat.patterns(0))];
        let tf = bf[0].data.start_states(20);
        let ab_flat = abayes(&tf, &bf);
        let sh_flat = sh_alrt(&tf, &bf, 200);
        assert!(ab_flat.values().all(|&p| (p - 1.0 / 3.0).abs() < 1e-4));
        assert!(sh_flat.values().all(|&s| s == 0.0));
    }
}
