//! Fast branch support methods: aBayes, SH-aLRT (RELL), TBE (Transfer Bootstrap Expectation),
//! and UFBoot (Ultrafast Bootstrap via stochastic NNI candidate pool + streaming RELL).
use super::*;

/// Result of Ultrafast Bootstrap (`--support ufb`).
pub(crate) struct UfbootResult {
    pub tree: Tree,
    pub support: BTreeMap<Vec<usize>, f64>,
    pub boot_trees: Vec<Tree>,
    pub pool_size: usize,
    pub rounds: usize,
    pub corr: f64,
}

/// Fast deterministic SplitMix64 + Xoshiro256** PRNG for rapid multinomial resampling.
pub(crate) struct FastRng {
    s: [u64; 4],
}

impl FastRng {
    pub(crate) fn new(mut seed: u64) -> Self {
        let mut next_sm = || {
            seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = seed;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        };
        Self {
            s: [next_sm(), next_sm(), next_sm(), next_sm()],
        }
    }

    #[inline]
    pub(crate) fn next_u64(&mut self) -> u64 {
        let result = self.s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        result
    }

    #[inline]
    pub(crate) fn range(&mut self, n: usize) -> usize {
        ((self.next_u64() as u128 * n as u128) >> 64) as usize
    }
}

/// Deterministic tie-breaker hash for reservoir sampling on exact likelihood ties (e.g. polytomies).
#[inline]
pub(crate) fn tie_hash(rep: usize, cand: usize) -> u64 {
    let mut x = (rep as u64)
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        .wrapping_add((cand as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9));
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// Draw `replicates` stratified multinomial RELL pattern-weight vectors across `blocks`.
/// For single-partition data this is standard multinomial site resampling; for partitioned data
/// each partition retains its exact site count.
fn rell_weights_blocks(blocks: &[Block], replicates: usize, seed: u64) -> Vec<Vec<u32>> {
    let total_pats: usize = blocks.iter().map(|b| b.data.columns.len()).sum();
    let mut maps: Vec<(usize, Vec<u32>)> = Vec::with_capacity(blocks.len());
    let mut offset = 0usize;
    for b in blocks {
        let block_sites: usize = b.data.columns.iter().map(|(_, w)| *w).sum();
        let mut s2p = Vec::with_capacity(block_sites);
        for (p, &(_, w)) in b.data.columns.iter().enumerate() {
            s2p.extend(std::iter::repeat_n((offset + p) as u32, w));
        }
        maps.push((block_sites, s2p));
        offset += b.data.columns.len();
    }
    let build_one = |r: usize| -> Vec<u32> {
        let mut rng =
            FastRng::new(seed.wrapping_add((r as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
        let mut counts = vec![0u32; total_pats];
        for (block_sites, s2p) in &maps {
            if *block_sites == 0 {
                continue;
            }
            for _ in 0..*block_sites {
                let pat = s2p[rng.range(*block_sites)] as usize;
                counts[pat] += 1;
            }
        }
        counts
    };
    if replicates >= 64 && rayon::current_num_threads() > 1 {
        (0..replicates).into_par_iter().map(build_one).collect()
    } else {
        (0..replicates).map(build_one).collect()
    }
}

/// Pearson correlation between two split-frequency maps over all splits with frequency >= 1%.
pub(crate) fn split_correlation(
    a: &BTreeMap<Vec<usize>, f64>,
    b: &BTreeMap<Vec<usize>, f64>,
) -> f64 {
    let mut keys: Vec<&Vec<usize>> = Vec::new();
    for (k, &v) in a {
        if v >= 0.01 {
            keys.push(k);
        }
    }
    for (k, &v) in b {
        if v >= 0.01 && !a.get(k).is_some_and(|&av| av >= 0.01) {
            keys.push(k);
        }
    }
    if keys.is_empty() {
        return 1.0;
    }
    let n = keys.len() as f64;
    let mut xs = Vec::with_capacity(keys.len());
    let mut ys = Vec::with_capacity(keys.len());
    let mut max_diff = 0.0_f64;
    for k in keys {
        let x = a.get(k).copied().unwrap_or(0.0);
        let y = b.get(k).copied().unwrap_or(0.0);
        max_diff = max_diff.max((x - y).abs());
        xs.push(x);
        ys.push(y);
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut cov = 0.0;
    let mut vx = 0.0;
    let mut vy = 0.0;
    for (&x, &y) in xs.iter().zip(&ys) {
        let dx = x - mx;
        let dy = y - my;
        cov += dx * dy;
        vx += dx * dx;
        vy += dy * dy;
    }
    if vx < 1e-12 && vy < 1e-12 {
        if max_diff < 1e-3 {
            1.0
        } else {
            0.0
        }
    } else if vx < 1e-12 || vy < 1e-12 {
        0.0
    } else {
        (cov / (vx * vy).sqrt()).clamp(-1.0, 1.0)
    }
}

/// Online streaming RELL pool for Ultrafast Bootstrap (constant memory in pool size).
struct UfbootPool {
    seen: HashSet<Vec<usize>>,
    trees: Vec<Tree>,
    splits: Vec<Option<Vec<Vec<usize>>>>,
    scores: Vec<f64>,
    best_boot_score: Vec<f64>,
    best_boot_tree: Vec<usize>,
    best_boot_ties: Vec<u32>,
    best_ml_idx: usize,
    best_ml_score: f64,
    top_indices: Vec<usize>,
}

impl UfbootPool {
    fn new(replicates: usize) -> Self {
        Self {
            seen: HashSet::new(),
            trees: Vec::new(),
            splits: Vec::new(),
            scores: Vec::new(),
            best_boot_score: vec![f64::NEG_INFINITY; replicates],
            best_boot_tree: vec![0; replicates],
            best_boot_ties: vec![0; replicates],
            best_ml_idx: 0,
            best_ml_score: f64::NEG_INFINITY,
            top_indices: Vec::new(),
        }
    }

    fn submit_batch(&mut self, candidates: Vec<(Tree, f64, Vec<f64>)>, rell: &[Vec<u32>]) -> bool {
        let mut batch: Vec<(usize, Vec<f64>)> = Vec::new();
        let mut improved_ml = false;
        for (tree, score, site_ll) in candidates {
            if !score.is_finite() {
                continue;
            }
            let key = topology_key(&tree);
            if !self.seen.insert(key) {
                continue;
            }
            let idx = self.trees.len();
            self.trees.push(tree);
            self.splits.push(None);
            self.scores.push(score);
            if score > self.best_ml_score + 1e-8 {
                self.best_ml_score = score;
                self.best_ml_idx = idx;
                improved_ml = true;
            }
            batch.push((idx, site_ll));
        }
        if batch.is_empty() {
            return false;
        }
        let update_rep =
            |(r, ((best_s, best_t), ties)): (usize, ((&mut f64, &mut usize), &mut u32))| {
                let w = &rell[r];
                for (idx, sll) in &batch {
                    let mut sum = 0.0_f64;
                    for (&c, &x) in w.iter().zip(sll.iter()) {
                        if c != 0 {
                            sum += (c as f64) * x;
                        }
                    }
                    if !sum.is_finite() {
                        continue;
                    }
                    if sum > *best_s + 1e-9 {
                        *best_s = sum;
                        *best_t = *idx;
                        *ties = 1;
                    } else if (sum - *best_s).abs() <= 1e-9 {
                        *ties += 1;
                        // Uniform reservoir tie-breaking prevents polytomies from inflating to 100%.
                        if tie_hash(r, *idx).is_multiple_of(*ties as u64) {
                            *best_t = *idx;
                        }
                    }
                }
            };
        if rell.len() >= 64 && rayon::current_num_threads() > 1 {
            self.best_boot_score
                .par_iter_mut()
                .zip(self.best_boot_tree.par_iter_mut())
                .zip(self.best_boot_ties.par_iter_mut())
                .enumerate()
                .for_each(update_rep);
        } else {
            self.best_boot_score
                .iter_mut()
                .zip(self.best_boot_tree.iter_mut())
                .zip(self.best_boot_ties.iter_mut())
                .enumerate()
                .for_each(update_rep);
        }
        // Maintain top-5 distinct highest-likelihood trees as perturbation seeds.
        let mut order: Vec<usize> = (0..self.trees.len()).collect();
        order.sort_by(|&a, &b| self.scores[b].total_cmp(&self.scores[a]));
        order.truncate(5);
        self.top_indices = order;
        improved_ml
    }

    fn split_frequencies_range(
        &mut self,
        range: std::ops::Range<usize>,
    ) -> BTreeMap<Vec<usize>, f64> {
        let len = range.len();
        if len == 0 {
            return BTreeMap::new();
        }
        let mut tree_counts: BTreeMap<usize, usize> = BTreeMap::new();
        for &idx in &self.best_boot_tree[range] {
            *tree_counts.entry(idx).or_default() += 1;
        }
        let mut split_counts: BTreeMap<Vec<usize>, usize> = BTreeMap::new();
        for (idx, count) in tree_counts {
            let sp = self.splits[idx].get_or_insert_with(|| self.trees[idx].splits());
            for s in sp.iter() {
                *split_counts.entry(s.clone()).or_default() += count;
            }
        }
        split_counts
            .into_iter()
            .map(|(s, c)| (s, c as f64 / len as f64))
            .collect()
    }
}

fn eval_tree_site_lls(tree: &Tree, blocks: &[Block], total_pats: usize) -> (f64, Vec<f64>) {
    let links = adjacency(tree);
    let mut site_ll = Vec::with_capacity(total_pats);
    let mut total = 0.0;
    for b in blocks {
        let terms = b.terms_with_links(tree, &links, 0, &mut []);
        let sll = b.site_log_likes(&terms, tree.edges[0].length);
        for (&x, &(_, w)) in sll.iter().zip(&b.data.columns) {
            total += x * w as f64;
        }
        site_ll.extend(sll);
    }
    (total, site_ll)
}

fn edge_split(tree: &Tree, e: usize) -> Vec<usize> {
    let [u, v] = tree.edges[e].ends;
    let mut ids = Vec::new();
    tree.leaves(u, v, &mut ids);
    ids.sort_unstable();
    if ids[0] == 0 {
        ids
    } else {
        (0..tree.n)
            .filter(|x| ids.binary_search(x).is_err())
            .collect()
    }
}

/// Evaluate unseen 1-step NNI neighbors of `tree` over `edges`, screening with a fast 1-edge
/// optimization before optionally running 5-edge local refit and exact site log-likelihoods.
#[allow(clippy::too_many_arguments)]
fn eval_selected_nni_neighborhood(
    tree: &Tree,
    edges: &[usize],
    blocks: &[Block],
    total_pats: usize,
    seen: &HashSet<Vec<usize>>,
    screen_cutoff: f64,
    deep_refit: bool,
    deep_cutoff: f64,
) -> Vec<(Tree, f64, Vec<f64>)> {
    if edges.is_empty() {
        return Vec::new();
    }
    let available = cache_budget_mib(2) as u128 * 1024 * 1024 / blocks[0].concurrent_starts as u128;
    let workers = ranking_workers(blocks, usize::MAX)
        .min((available / cache_bytes(blocks).max(1)).max(1) as usize)
        .min(edges.len());
    let span = edges.len().div_ceil(workers);
    let run = |chunk: &[usize]| -> Vec<(Tree, f64, Vec<f64>)> {
        let mut caches = cache(blocks, workers);
        let mut out = Vec::with_capacity(chunk.len() * 2);
        for &e in chunk {
            for (mut trial, _) in tree.around(e) {
                let key = topology_key(&trial);
                if seen.contains(&key) {
                    continue;
                }
                if trial.edges[e].length < 1e-4 {
                    trial.edges[e].length = 0.005;
                }
                let links = adjacency(&trial);
                let s1 = optimize_with_links(&mut trial, &links, blocks, e, &mut caches);
                if !s1.is_finite() || s1 < screen_cutoff {
                    continue;
                }
                let score = if deep_refit || s1 >= deep_cutoff {
                    let local = trial.local_edges(e);
                    for &id in &local {
                        if id != e {
                            optimize_with_links(&mut trial, &links, blocks, id, &mut caches);
                        }
                    }
                    optimize_with_links(&mut trial, &links, blocks, e, &mut caches)
                } else {
                    s1
                };
                let mut site_ll = Vec::with_capacity(total_pats);
                for (b, c) in blocks.iter().zip(caches.iter_mut()) {
                    let terms = b.terms_with_links(&trial, &links, e, c);
                    site_ll.extend(b.site_log_likes(&terms, trial.edges[e].length));
                }
                out.push((trial, score, site_ll));
            }
        }
        out
    };
    if workers == 1 {
        run(edges)
    } else {
        edges.par_chunks(span).flat_map(run).collect()
    }
}

fn eval_one_step_nni_neighborhood(
    tree: &Tree,
    blocks: &[Block],
    total_pats: usize,
    seen: &HashSet<Vec<usize>>,
) -> Vec<(Tree, f64, Vec<f64>)> {
    let edges = dfs_internal_edges(tree);
    eval_selected_nni_neighborhood(
        tree,
        &edges,
        blocks,
        total_pats,
        seen,
        f64::NEG_INFINITY,
        true,
        f64::NEG_INFINITY,
    )
}

/// Select internal edges of `tree` to expand during UFBoot frontier search:
/// all internal edges for small trees (n <= 24), or uncertain edges (< 99.5% support)
/// together with their adjacent internal edges for larger trees.
fn select_expansion_edges(tree: &Tree, cur_freqs: &BTreeMap<Vec<usize>, f64>) -> Vec<usize> {
    let all = dfs_internal_edges(tree);
    if tree.n <= 24 || all.len() <= 20 {
        return all;
    }
    let mut uncertain_nodes = HashSet::new();
    let mut keep = HashSet::new();
    for &e in &all {
        let sp = edge_split(tree, e);
        if cur_freqs.get(&sp).copied().unwrap_or(0.0) < 0.995 {
            keep.insert(e);
            let [a, b] = tree.edges[e].ends;
            uncertain_nodes.insert(a);
            uncertain_nodes.insert(b);
        }
    }
    for &e in &all {
        let [a, b] = tree.edges[e].ends;
        if uncertain_nodes.contains(&a) || uncertain_nodes.contains(&b) {
            keep.insert(e);
        }
    }
    if keep.len() < 6 {
        let mut by_len = all.clone();
        by_len.sort_by(|&a, &b| tree.edges[a].length.total_cmp(&tree.edges[b].length));
        for e in by_len.into_iter().take(6) {
            keep.insert(e);
        }
    }
    all.into_iter().filter(|e| keep.contains(e)).collect()
}

fn perturb_tree(tree: &Tree, k_swaps: usize, weak_edges: &[usize], rng: &mut FastRng) -> Tree {
    let mut cur = tree.clone();
    let all_internal = dfs_internal_edges(&cur);
    if all_internal.is_empty() {
        return cur;
    }
    for _ in 0..k_swaps {
        let e = if !weak_edges.is_empty() && rng.range(10) < 8 {
            weak_edges[rng.range(weak_edges.len())]
        } else {
            all_internal[rng.range(all_internal.len())]
        };
        let mut alts = cur.around(e);
        if alts.is_empty() {
            continue;
        }
        let pick = rng.range(alts.len());
        let (mut next, _) = alts.swap_remove(pick);
        if next.edges[e].length < 1e-4 {
            next.edges[e].length = 0.005;
        }
        cur = next;
    }
    cur
}

fn climb_nni_trajectory(
    start: Tree,
    blocks: &[Block],
    best_ml_score: f64,
    seen: &HashSet<Vec<usize>>,
    total_pats: usize,
    max_steps: usize,
) -> Vec<(Tree, f64, Vec<f64>)> {
    let mut cur = start;
    sweep(&mut cur, blocks);
    let total = |t: &Tree| blocks.iter().map(|x| x.score(t)).sum::<f64>();
    let mut score = total(&cur);
    let window = 200.0;
    let mut collected: Vec<(Tree, f64, Vec<f64>)> = Vec::new();
    let mut local_seen: HashSet<Vec<usize>> = HashSet::new();

    let maybe_collect = |t: &Tree,
                         s: f64,
                         local_seen: &mut HashSet<Vec<usize>>,
                         collected: &mut Vec<(Tree, f64, Vec<f64>)>| {
        if !s.is_finite() || s < best_ml_score - window {
            return;
        }
        let key = topology_key(t);
        if !seen.contains(&key) && local_seen.insert(key) {
            let (exact_s, sll) = eval_tree_site_lls(t, blocks, total_pats);
            collected.push((t.clone(), exact_s, sll));
        }
    };

    for _ in 0..max_steps {
        maybe_collect(&cur, score, &mut local_seen, &mut collected);
        let ranked = rank_nni(&cur, blocks);
        let mut caches = cache(blocks, 1);
        let next = cur.batch_nni(
            ranked.clone(),
            16,
            &mut score,
            |trial, e| {
                let mut value = f64::NEG_INFINITY;
                for id in trial.local_edges(e) {
                    value = optimize(trial, blocks, id, &mut caches);
                }
                value
            },
            total,
        );
        drop(caches);
        if let Some(mut better) = next {
            sweep(&mut better, blocks);
            let value = total(&better);
            if value.is_finite() && value >= score {
                score = value;
                cur = better;
            } else {
                cur = better;
            }
        } else {
            // Reached a local NNI optimum: also evaluate up to 2 best unseen 1-step neighbors
            // within 30 lnL of the ML score to enrich the RELL candidate pool.
            let mut near: Vec<&Nni> = ranked
                .iter()
                .filter(|r| r.score.is_finite() && r.score >= best_ml_score - 30.0)
                .collect();
            near.sort_by(|a, b| b.score.total_cmp(&a.score));
            let mut added_near = 0usize;
            for r in near {
                if added_near >= 2 {
                    break;
                }
                let (mut nb, _) = cur.around(r.edge).swap_remove(r.index);
                let key = topology_key(&nb);
                if seen.contains(&key) || !local_seen.insert(key) {
                    continue;
                }
                nb.edges[r.edge].length = r.length.max(1e-5);
                let mut caches = cache(blocks, 1);
                let links = adjacency(&nb);
                for id in nb.local_edges(r.edge) {
                    optimize_with_links(&mut nb, &links, blocks, id, &mut caches);
                }
                let exact_s = optimize_with_links(&mut nb, &links, blocks, r.edge, &mut caches);
                let mut sll = Vec::with_capacity(total_pats);
                for (b, c) in blocks.iter().zip(caches.iter_mut()) {
                    let terms = b.terms_with_links(&nb, &links, r.edge, c);
                    sll.extend(b.site_log_likes(&terms, nb.edges[r.edge].length));
                }
                collected.push((nb, exact_s, sll));
                added_near += 1;
            }
            break;
        }
    }
    maybe_collect(&cur, score, &mut local_seen, &mut collected);
    collected
}

/// Ultrafast Bootstrap (UFBoot2-style; Minh et al., 2013; Hoang et al., 2018) with
/// bootstrap-guided frontier expansion: winning replicate topologies expand their local
/// NNI neighborhoods so each RELL bootstrap replicate effectively hill-climbs directly
/// on its own resampled alignment while sharing cached partial likelihoods across all replicates.
pub(super) fn ufboot(
    tree: &Tree,
    blocks: &[Block],
    finalists: &[(Tree, Vec<Block>, f64)],
    replicates: usize,
    seed: Option<u64>,
) -> UfbootResult {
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
    let total_pats: usize = blocks.iter().map(|b| b.data.columns.len()).sum();
    let rell_seed = seed.map_or(0x0F80_0726, |s| s ^ 0x0F80_0726);
    let pert_seed = seed.map_or(0x570C_4A57_2026, |s| s.rotate_left(17) ^ 0x570C_4A57_2026);
    let rell = rell_weights_blocks(blocks, reps, rell_seed);
    let mut pool = UfbootPool::new(reps);
    let mut expanded: HashSet<usize> = HashSet::new();

    let polish_new_ml = |pool: &mut UfbootPool, expanded: &mut HashSet<usize>| {
        let idx = pool.best_ml_idx;
        let mut better = pool.trees[idx].clone();
        let mut bs = pool.best_ml_score;
        polish(&mut better, blocks, &mut bs);
        sweep(&mut better, blocks);
        let (exact_s, exact_ll) = eval_tree_site_lls(&better, blocks, total_pats);
        pool.trees[idx] = better.clone();
        pool.scores[idx] = exact_s;
        pool.best_ml_score = exact_s;
        pool.splits[idx] = None;
        for (r, w) in rell.iter().enumerate() {
            let sum: f64 = w
                .iter()
                .zip(&exact_ll)
                .filter(|&(&c, _)| c != 0)
                .map(|(&c, &x)| c as f64 * x)
                .sum();
            if sum > pool.best_boot_score[r] + 1e-9 {
                pool.best_boot_score[r] = sum;
                pool.best_boot_tree[r] = idx;
                pool.best_boot_ties[r] = 1;
            }
        }
        expanded.insert(idx);
        let shell = eval_one_step_nni_neighborhood(&better, blocks, total_pats, &pool.seen);
        pool.submit_batch(shell, &rell);
    };

    // Wave 0: Seed with initial ML tree, multi-start finalists, and ALL 1-step NNI neighbors.
    let mut seeds = Vec::with_capacity(1 + finalists.len());
    let (ml_s, ml_ll) = eval_tree_site_lls(tree, blocks, total_pats);
    seeds.push((tree.clone(), ml_s, ml_ll));
    for (ft, _, _) in finalists {
        if topology_key(ft) != topology_key(tree) {
            let (s, sll) = eval_tree_site_lls(ft, blocks, total_pats);
            seeds.push((ft.clone(), s, sll));
        }
    }
    pool.submit_batch(seeds, &rell);
    expanded.insert(pool.best_ml_idx);
    let nni_neighbors = eval_one_step_nni_neighborhood(tree, blocks, total_pats, &pool.seen);
    if pool.submit_batch(nni_neighbors, &rell) {
        polish_new_ml(&mut pool, &mut expanded);
    }

    // Waves 1..=max_waves: Bootstrap-Guided Frontier Expansion + targeted stochastic escape.
    let mut rounds_done = 0usize;
    let mut last_corr = f64::NAN;
    if tree.n > 4 {
        let max_topos = if tree.n == 5 { 15usize } else { usize::MAX };
        let max_waves = 8usize;
        let batch_expand = 5usize;
        let mut rng = FastRng::new(pert_seed);
        let mut prev_freqs = pool.split_frequencies_range(0..reps);

        for wave in 1..=max_waves {
            if pool.trees.len() >= max_topos {
                break;
            }
            let mut win_counts: BTreeMap<usize, usize> = BTreeMap::new();
            for &idx in &pool.best_boot_tree {
                *win_counts.entry(idx).or_default() += 1;
            }
            let mut frontier: Vec<(usize, usize)> = win_counts
                .into_iter()
                .filter(|&(idx, c)| c >= 1 && !expanded.contains(&idx))
                .collect();
            frontier.sort_by(|&(ia, ca), &(ib, cb)| {
                cb.cmp(&ca)
                    .then_with(|| pool.scores[ib].total_cmp(&pool.scores[ia]))
            });
            frontier.truncate(batch_expand);

            let mut improved_ml = false;
            if frontier.is_empty() {
                let close_alt = pool
                    .scores
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| i != pool.best_ml_idx)
                    .map(|(_, &s)| s)
                    .fold(f64::NEG_INFINITY, f64::max)
                    >= pool.best_ml_score - 30.0;
                if wave == 1 && close_alt {
                    rounds_done = wave;
                    let seed_tree = pool.trees[pool.best_ml_idx].clone();
                    let n_int = seed_tree.n.saturating_sub(3).max(1);
                    let k = (n_int / 2).clamp(2, 10).min(n_int);
                    for _ in 0..2 {
                        let perturbed = perturb_tree(&seed_tree, k, &[], &mut rng);
                        let cands = climb_nni_trajectory(
                            perturbed,
                            blocks,
                            pool.best_ml_score,
                            &pool.seen,
                            total_pats,
                            4,
                        );
                        if pool.submit_batch(cands, &rell) {
                            improved_ml = true;
                        }
                    }
                    if improved_ml {
                        polish_new_ml(&mut pool, &mut expanded);
                        prev_freqs = pool.split_frequencies_range(0..reps);
                        continue;
                    }
                }
                break;
            }

            rounds_done = wave;
            let cur_freqs_pre = pool.split_frequencies_range(0..reps);
            for (idx, wins) in frontier {
                expanded.insert(idx);
                let mut parent = pool.trees[idx].clone();
                if wins >= 15 {
                    sweep(&mut parent, blocks);
                    let (ps, psll) = eval_tree_site_lls(&parent, blocks, total_pats);
                    if ps.is_finite() && ps > pool.scores[idx] + 1e-6 {
                        pool.trees[idx] = parent.clone();
                        pool.scores[idx] = ps;
                        if ps > pool.best_ml_score + 1e-8 {
                            pool.best_ml_score = ps;
                            pool.best_ml_idx = idx;
                            improved_ml = true;
                        }
                        for (r, w) in rell.iter().enumerate() {
                            let sum: f64 = w
                                .iter()
                                .zip(&psll)
                                .filter(|&(&c, _)| c != 0)
                                .map(|(&c, &x)| c as f64 * x)
                                .sum();
                            if sum > pool.best_boot_score[r] + 1e-9 {
                                pool.best_boot_score[r] = sum;
                                pool.best_boot_tree[r] = idx;
                                pool.best_boot_ties[r] = 1;
                            }
                        }
                    }
                }
                let edges = select_expansion_edges(&parent, &cur_freqs_pre);
                let cutoff = (pool.scores[idx] - 40.0).min(pool.best_ml_score - 80.0);
                let neighbors = eval_selected_nni_neighborhood(
                    &parent,
                    &edges,
                    blocks,
                    total_pats,
                    &pool.seen,
                    cutoff,
                    parent.n <= 20,
                    pool.best_ml_score - 5.0,
                );
                if pool.submit_batch(neighbors, &rell) {
                    improved_ml = true;
                }
            }

            if wave == 2 {
                let seed_tree = pool.trees[pool.best_ml_idx].clone();
                let weak = select_expansion_edges(&seed_tree, &cur_freqs_pre);
                let n_int = seed_tree.n.saturating_sub(3).max(1);
                let k = (n_int / 3).clamp(2, 8).min(n_int);
                for _ in 0..2 {
                    let perturbed = perturb_tree(&seed_tree, k, &weak, &mut rng);
                    let cands = climb_nni_trajectory(
                        perturbed,
                        blocks,
                        pool.best_ml_score,
                        &pool.seen,
                        total_pats,
                        4,
                    );
                    if pool.submit_batch(cands, &rell) {
                        improved_ml = true;
                    }
                }
            }

            if improved_ml {
                polish_new_ml(&mut pool, &mut expanded);
            }

            let cur_freqs = pool.split_frequencies_range(0..reps);
            let r_conv = split_correlation(&prev_freqs, &cur_freqs);
            let mut max_diff = 0.0_f64;
            for (k, &v) in &cur_freqs {
                max_diff = max_diff.max((v - prev_freqs.get(k).copied().unwrap_or(0.0)).abs());
            }
            for (k, &v) in &prev_freqs {
                if !cur_freqs.contains_key(k) {
                    max_diff = max_diff.max(v);
                }
            }
            last_corr = r_conv;
            prev_freqs = cur_freqs;
            if wave >= 3 && !improved_ml && r_conv >= 0.995 && max_diff < 0.015 {
                break;
            }
        }
    }

    let best_tree = pool.trees[pool.best_ml_idx].clone();
    let final_freqs = pool.split_frequencies_range(0..reps);
    let support: BTreeMap<Vec<usize>, f64> = best_tree
        .splits()
        .into_iter()
        .map(|s| {
            let pct = 100.0 * final_freqs.get(&s).copied().unwrap_or(0.0);
            (s, pct)
        })
        .collect();
    let half = reps / 2;
    let corr = if last_corr.is_finite() {
        last_corr
    } else if half > 0 {
        let f1 = pool.split_frequencies_range(0..half);
        let f2 = pool.split_frequencies_range(half..reps);
        split_correlation(&f1, &f2)
    } else {
        1.0
    };
    let boot_trees: Vec<Tree> = pool
        .best_boot_tree
        .iter()
        .map(|&idx| pool.trees[idx].clone())
        .collect();

    UfbootResult {
        tree: best_tree,
        support,
        boot_trees,
        pool_size: pool.trees.len(),
        rounds: rounds_done,
        corr,
    }
}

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

    #[test]
    fn ufboot_gives_high_support_to_true_clades_and_low_to_ambiguous() {
        // 6-taxon alignment: strong clades {a,b}, {c,d}, {e,f}.
        let strong = Alignment::parse(
            ">a\nAAAAAAAAAAAAAAAACCCCCCCCCCCCCCCCGGGGGGGGGGGGGGGG\n\
             >b\nAAAAAAAAAAAAAAAACCCCCCCCCCCCCCCCGGGGGGGGGGGGGGGG\n\
             >c\nTTTTTTTTTTTTTTTTAAAAAAAAAAAAAAAAAACCCCCCCCCCCCCC\n\
             >d\nTTTTTTTTTTTTTTTTAAAAAAAAAAAAAAAAAACCCCCCCCCCCCCC\n\
             >e\nGGGGGGGGGGGGGGGGTTTTTTTTTTTTTTTTAAAAAAAAAAAAAAAA\n\
             >f\nGGGGGGGGGGGGGGGGTTTTTTTTTTTTTTTTAAAAAAAAAAAAAAAA\n",
        )
        .unwrap();
        let b = [Block::new("JC69", strong.patterns(0))];
        let mut t = b[0].data.start();
        sweep(&mut t, &b);
        let res = ufboot(&t, &b, &[], 500, None);
        assert_eq!(res.boot_trees.len(), 500);
        assert!(res.pool_size >= 3);
        assert!(res.corr >= 0.90, "expected corr >= 0.90, got {}", res.corr);
        for (split, &val) in &res.support {
            assert!(
                val >= 95.0,
                "expected strong clade {split:?} >= 95%, got {val}"
            );
        }

        // Completely uninformative flat alignment: tie-breaking keeps polytomy near ~33%, NOT 100%!
        let flat = Alignment::parse(">a\nAAAA\n>b\nAAAA\n>c\nAAAA\n>d\nAAAA\n").unwrap();
        let bf = [Block::new("JC69", flat.patterns(0))];
        let tf = bf[0].data.start();
        let res_flat = ufboot(&tf, &bf, &[], 1000, None);
        assert_eq!(res_flat.pool_size, 3);
        for (split, &val) in &res_flat.support {
            assert!(
                (20.0..=50.0).contains(&val),
                "expected flat polytomy {split:?} near 33%, got {val}"
            );
        }
    }
}
