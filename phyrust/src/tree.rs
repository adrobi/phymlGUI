use std::collections::BTreeMap;

#[derive(Clone)]
pub struct Edge {
    pub ends: [usize; 2],
    pub length: f64,
}
#[derive(Clone)]
pub struct Tree {
    pub n: usize,
    pub edges: Vec<Edge>,
}
// A paired rearrangement changes only the attachment of five boundary
// edges. Keep that patch until the candidate is actually evaluated.
pub(crate) struct PairMove {
    pub i: usize,
    pub j: usize,
    pub boundary: [usize; 5],
    ends: [[usize; 2]; 5],
}
impl PairMove {
    pub fn apply(&self, source: &Tree) -> Tree {
        let mut t = source.clone();
        for (edge, ends) in self.boundary.iter().zip(self.ends) {
            t.edges[*edge].ends = ends;
        }
        t
    }
}

#[derive(Clone)]
pub(crate) struct Nni {
    pub edge: usize,
    pub index: usize,
    pub length: f64,
    pub score: f64,
    patch: Option<[(usize, Edge); 5]>,
}
impl Nni {
    pub fn new(edge: usize, index: usize, length: f64, score: f64) -> Self {
        Self {
            edge,
            index,
            length,
            score,
            patch: None,
        }
    }
}
pub type Supports = BTreeMap<Vec<usize>, usize>;

impl Tree {
    pub fn nj(d: Vec<Vec<f64>>) -> Self {
        if d.len() >= 1024 {
            Self::sorted_nj(d)
        } else {
            Self::dense_nj(d)
        }
    }

    fn dense_nj(mut d: Vec<Vec<f64>>) -> Self {
        let n = d.len();
        let mut active: Vec<_> = (0..n).collect();
        let mut edges = Vec::new();
        let mut add = |a, b, l: f64| {
            edges.push(Edge {
                ends: [a, b],
                length: l.clamp(1e-7, 10.),
            })
        };
        while active.len() > 3 {
            let k = (active.len() - 2) as f64;
            let sums: Vec<f64> = active
                .iter()
                .map(|&i| active.iter().map(|&j| d[i][j]).sum())
                .collect();
            let mut best = (f64::INFINITY, 0, 1);
            for (i, &a) in active.iter().enumerate() {
                for (j, &b) in active.iter().enumerate().skip(i + 1) {
                    let q = k * d[a][b] - sums[i] - sums[j];
                    if q < best.0 {
                        best = (q, i, j);
                    }
                }
            }
            let (_, i, j) = best;
            let b = active.remove(j);
            let a = active.remove(i);
            let l = (d[a][b] + (sums[i] - sums[j]) / k) / 2.;
            let u = d.len();
            add(a, u, l);
            add(b, u, d[a][b] - l);
            let dab = d[a][b];
            let mut row = vec![0.; u + 1];
            for (v, r) in d.iter_mut().enumerate() {
                row[v] = (r[a] + r[b] - dab) / 2.;
                r.push(row[v]);
            }
            d.push(row);
            active.push(u);
        }
        for i in 0..3 {
            let (a, b, c) = (active[i], active[(i + 1) % 3], active[(i + 2) % 3]);
            add(a, d.len(), (d[a][b] + d[a][c] - d[b][c]) / 2.);
        }
        Self { n, edges }
    }
    // Each active pair occurs once, in the newer node's list. Retired
    // node IDs never return, even when their distance slot is reused.
    fn sorted_nj(mut d: Vec<Vec<f64>>) -> Self {
        let n = d.len();
        let mut active: Vec<_> = (0..n).collect();
        let mut slots = active.clone();
        let mut alive = vec![true; 2 * n];
        let mut sums: Vec<f64> = d.iter().map(|row| row.iter().sum()).collect();
        let mut lists: Vec<Vec<u32>> = (0..n)
            .map(|i| {
                let mut ids: Vec<_> = (0..i as u32).collect();
                ids.sort_unstable_by(|&a, &b| d[i][a as usize].total_cmp(&d[i][b as usize]));
                ids
            })
            .collect();
        let mut edges = Vec::with_capacity(2 * n - 3);
        while active.len() > 3 {
            let k = (active.len() - 2) as f64;
            let ceiling = active
                .iter()
                .map(|&i| sums[i])
                .fold(f64::NEG_INFINITY, f64::max);
            let mut best = (f64::INFINITY, usize::MAX, usize::MAX);
            for &b in &active {
                let row = &d[slots[b]];
                for &id in &lists[b] {
                    let a = id as usize;
                    if !alive[a] {
                        continue;
                    }
                    let kd = k * row[slots[a]];
                    // Sorted distances bound every subsequent active Q.
                    if kd - ceiling - sums[b] > best.0 {
                        break;
                    }
                    let candidate = (kd - sums[a] - sums[b], a, b);
                    if candidate < best {
                        best = candidate;
                    }
                }
            }
            let (_, a, b) = best;
            let (sa, sb) = (slots[a], slots[b]);
            let dab = d[sa][sb];
            let length = (dab + (sums[a] - sums[b]) / k) / 2.;
            let u = slots.len();
            for (v, l) in [(a, length), (b, dab - length)] {
                edges.push(Edge {
                    ends: [v, u],
                    length: l.clamp(1e-7, 10.),
                });
                alive[v] = false;
                lists[v] = Vec::new();
            }
            active.retain(|&v| alive[v]);
            let mut sum = 0.;
            for &v in &active {
                let sv = slots[v];
                let pair = d[sv][sa] + d[sv][sb];
                let x = (pair - dab) / 2.;
                sums[v] += x - pair;
                sum += x;
                d[sv][sa] = x;
                d[sa][sv] = x;
            }
            d[sb] = Vec::new();
            let mut ids: Vec<_> = active.iter().map(|&v| v as u32).collect();
            ids.sort_unstable_by(|&i, &j| {
                d[sa][slots[i as usize]].total_cmp(&d[sa][slots[j as usize]])
            });
            lists.push(ids);
            slots.push(sa);
            active.push(u);
            sums.push(sum);
        }
        for i in 0..3 {
            let (a, b, c) = (active[i], active[(i + 1) % 3], active[(i + 2) % 3]);
            let (x, y, z) = (slots[a], slots[b], slots[c]);
            edges.push(Edge {
                ends: [a, slots.len()],
                length: ((d[x][y] + d[x][z] - d[y][z]) / 2.).clamp(1e-7, 10.),
            });
        }
        Self { n, edges }
    }

    pub fn children(&self, u: usize, parent: usize) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.edges.iter().enumerate().filter_map(move |(i, e)| {
            let [a, b] = e.ends;
            let v = if a == u {
                b
            } else if b == u {
                a
            } else {
                return None;
            };
            (v != parent).then_some((v, i))
        })
    }
    // Each internal edge admits two distinct NNI alternatives.
    pub fn neighbors(&self) -> Vec<(Self, usize)> {
        (0..self.edges.len()).flat_map(|i| self.around(i)).collect()
    }
    pub(crate) fn around(&self, index: usize) -> Vec<(Self, usize)> {
        let mut out = vec![];
        let edge = &self.edges[index];
        {
            let [a, b] = edge.ends;
            if a < self.n || b < self.n {
                return out;
            }
            let (_, left) = self.children(a, b).next().unwrap();
            for (_, right) in self.children(b, a) {
                let mut t = self.clone();
                for (i, old, new) in [(left, a, b), (right, b, a)] {
                    for v in &mut t.edges[i].ends {
                        if *v == old {
                            *v = new;
                        }
                    }
                }
                out.push((t, index))
            }
        }
        out
    }
    pub(crate) fn local_edges(&self, e: usize) -> [usize; 5] {
        let [a, b] = self.edges[e].ends;
        let mut adjacent = self
            .children(a, b)
            .chain(self.children(b, a))
            .map(|(_, i)| i);
        [
            adjacent.next().unwrap(),
            adjacent.next().unwrap(),
            adjacent.next().unwrap(),
            adjacent.next().unwrap(),
            e,
        ]
    }

    // Only copy disjoint five-edge patches. Their likelihood gains are
    // not additive, so rescore the batch and the best single from scratch.
    pub(crate) fn batch_nni(
        &self,
        mut ranked: Vec<Nni>,
        limit: usize,
        score: &mut f64,
        mut refit: impl FnMut(&mut Tree, usize) -> f64,
        evaluate: impl Fn(&Tree) -> f64,
    ) -> Option<Tree> {
        ranked.retain(|r| r.score.is_finite());
        ranked.sort_by(|x, y| y.score.total_cmp(&x.score));
        ranked.truncate(limit);
        for r in &mut ranked {
            let mut other = self.around(r.edge).swap_remove(r.index).0;
            other.edges[r.edge].length = r.length;
            r.score = refit(&mut other, r.edge);
            r.patch = Some(
                other
                    .local_edges(r.edge)
                    .map(|id| (id, other.edges[id].clone())),
            );
        }
        ranked.retain(|r| r.score.is_finite() && r.score > *score + 1e-8);
        ranked.sort_by(|x, y| y.score.total_cmp(&x.score));
        let mut used = vec![false; self.edges.len()];
        let mut combined = self.clone();
        let mut best = None;
        let mut accepted = 0;
        for r in ranked {
            let patch = r.patch.unwrap();
            if patch.iter().any(|(id, _)| used[*id]) {
                continue;
            }
            for (id, edge) in patch {
                used[id] = true;
                combined.edges[id] = edge;
            }
            accepted += 1;
            if accepted == 1 {
                let exact = evaluate(&combined);
                if exact.is_finite() && exact > *score + 1e-8 {
                    best = Some(combined.clone());
                    *score = exact;
                }
            }
        }
        if accepted > 1 {
            let exact = evaluate(&combined);
            if exact.is_finite() && exact > *score + 1e-8 {
                *score = exact;
                best = Some(combined);
            }
        }
        best
    }

    // Two adjacent internal edges define five boundary subtrees.
    // Choose the central subtree, then one of three pairings of the rest.
    pub fn paired(&self) -> Vec<(Self, usize, usize, [usize; 5])> {
        self.pair_moves(usize::MAX)
            .into_iter()
            .map(|m| (m.apply(self), m.i, m.j, m.boundary))
            .collect()
    }

    pub(crate) fn pair_moves(&self, limit: usize) -> Vec<PairMove> {
        let mut adj = vec![Vec::new(); 2 * self.n - 2];
        for (i, e) in self.edges.iter().enumerate() {
            let [a, b] = e.ends;
            adj[a].push((b, i));
            adj[b].push((a, i));
        }
        let mut pairs = Vec::new();
        for (middle, links) in adj.iter().enumerate().skip(self.n) {
            for k in 0..3 {
                let (left, i) = links[(k + 1) % 3];
                let (right, j) = links[(k + 2) % 3];
                if left >= self.n && right >= self.n {
                    pairs.push((middle, k, i, j));
                }
            }
        }
        if pairs.len() > limit {
            pairs.sort_by(|&(_, _, i, j), &(_, _, a, b)| {
                (self.edges[i].length + self.edges[j].length)
                    .total_cmp(&(self.edges[a].length + self.edges[b].length))
            });
            pairs.truncate(limit);
        }
        let mut out = Vec::new();
        for (middle, k, i, j) in pairs {
            let links = &adj[middle];
            let left = links[(k + 1) % 3].0;
            let right = links[(k + 2) % 3].0;
            let mut tips = vec![links[k]];
            tips.extend(adj[left].iter().copied().filter(|x| x.0 != middle));
            tips.extend(adj[right].iter().copied().filter(|x| x.0 != middle));
            let boundary = std::array::from_fn(|z| tips[z].1);
            for center in 0..5 {
                let rest: Vec<_> = (0..5).filter(|x| *x != center).collect();
                for partner in 1..4 {
                    if center == 0 && partner == 1 {
                        continue;
                    }
                    let ends = std::array::from_fn(|z| {
                        let u = tips[z].0;
                        let dest = if z == center {
                            middle
                        } else if z == rest[0] || z == rest[partner] {
                            left
                        } else {
                            right
                        };
                        [u, dest]
                    });
                    out.push(PairMove {
                        i,
                        j,
                        boundary,
                        ends,
                    });
                }
            }
        }
        out
    }

    pub fn leaves(&self, u: usize, parent: usize, ids: &mut Vec<usize>) {
        if u < self.n {
            ids.push(u);
        }
        for (v, _) in self.children(u, parent) {
            self.leaves(v, u, ids)
        }
    }
    pub(crate) fn split(&self, u: usize, parent: usize) -> Vec<usize> {
        let mut ids = vec![];
        self.leaves(u, parent, &mut ids);
        ids.sort_unstable();
        if ids[0] != 0 {
            return (0..self.n)
                .filter(|i| ids.binary_search(i).is_err())
                .collect();
        }
        ids
    }
    pub fn splits(&self) -> Vec<Vec<usize>> {
        self.edges
            .iter()
            .filter(|e| e.ends.iter().all(|&x| x >= self.n))
            .map(|e| self.split(e.ends[0], e.ends[1]))
            .collect()
    }
    pub fn newick(&self, names: &[String], support: &Supports, reps: usize) -> String {
        fn render(
            t: &Tree,
            u: usize,
            parent: usize,
            names: &[String],
            sup: &Supports,
            reps: usize,
        ) -> String {
            if u < t.n {
                let s = &names[u];
                return if s.chars().all(|c| c.is_alphanumeric() || "_.-".contains(c)) {
                    s.clone()
                } else {
                    format!("'{}'", s.replace('\'', "''"))
                };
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
            if reps > 0 && parent != usize::MAX {
                let count = sup.get(&t.split(u, parent)).copied().unwrap_or_default();
                node.push_str(&format!("{:.2}", 100. * count as f64 / reps as f64));
            }
            node
        }
        format!(
            "{};",
            render(self, self.n, usize::MAX, names, support, reps)
        )
    }
    pub fn newick_labeled(
        &self,
        names: &[String],
        labels: &BTreeMap<Vec<usize>, String>,
    ) -> String {
        fn render(
            t: &Tree,
            u: usize,
            parent: usize,
            names: &[String],
            labels: &BTreeMap<Vec<usize>, String>,
        ) -> String {
            if u < t.n {
                let s = &names[u];
                return if s.chars().all(|c| c.is_alphanumeric() || "_.-".contains(c)) {
                    s.clone()
                } else {
                    format!("'{}'", s.replace('\'', "''"))
                };
            }
            let parts = t
                .children(u, parent)
                .map(|(v, i)| {
                    format!(
                        "{}:{:.10}",
                        render(t, v, u, names, labels),
                        t.edges[i].length
                    )
                })
                .collect::<Vec<_>>()
                .join(",");
            let mut node = format!("({parts})");
            if parent != usize::MAX {
                if let Some(label) = labels.get(&t.split(u, parent)) {
                    node.push_str(label);
                }
            }
            node
        }
        format!("{};", render(self, self.n, usize::MAX, names, labels))
    }
    pub fn newick_named_nodes(&self, names: &[String], node_names: &[String]) -> String {
        fn render(
            t: &Tree,
            u: usize,
            parent: usize,
            names: &[String],
            node_names: &[String],
        ) -> String {
            if u < t.n {
                let s = &names[u];
                return if s.chars().all(|c| c.is_alphanumeric() || "_.-".contains(c)) {
                    s.clone()
                } else {
                    format!("'{}'", s.replace('\'', "''"))
                };
            }
            let parts = t
                .children(u, parent)
                .map(|(v, i)| {
                    format!(
                        "{}:{:.10}",
                        render(t, v, u, names, node_names),
                        t.edges[i].length
                    )
                })
                .collect::<Vec<_>>()
                .join(",");
            format!("({parts}){}", node_names[u - t.n])
        }
        format!("{};", render(self, self.n, usize::MAX, names, node_names))
    }
}

impl Tree {
    pub fn signature(&self) -> Vec<Vec<usize>> {
        let mut key = self.splits();
        key.sort_unstable();
        key
    }

    // First start is NJ. Generate reproducible alternative topologies by
    // relabelling tips. Do not spend search time twice on the same split set.
    pub fn starts(&self, count: usize) -> Vec<Self> {
        use rand::{rngs::StdRng, seq::SliceRandom, SeedableRng};
        let mut rng = StdRng::seed_from_u64(42);
        let mut starts = vec![self.clone()];
        if count == 1 {
            return starts;
        }
        let mut seen = std::collections::BTreeSet::from([self.signature()]);
        let mut ids: Vec<_> = (0..self.n).collect();
        for _ in 0..count * 32 {
            if starts.len() == count {
                break;
            }
            ids.shuffle(&mut rng);
            let mut t = self.clone();
            for e in &mut t.edges {
                for id in &mut e.ends {
                    if *id < self.n {
                        *id = ids[*id];
                    }
                }
            }
            if seen.insert(t.signature()) {
                starts.push(t);
            }
        }
        starts
    }

    // Extra search after NNI polishing. Bound both the depth and the number
    // of restarts. A local estimate only ranks candidates, never commits one.
    pub(crate) fn adaptive_spr(
        &mut self,
        score: &mut f64,
        mut rank: impl FnMut(&Tree, &mut [(Tree, usize)]) -> Vec<f64>,
        mut refit: impl FnMut(&mut Tree, usize),
        evaluate: impl Fn(&Tree) -> f64,
    ) -> usize {
        use rand::SeedableRng;
        let mut rng = rand::rngs::StdRng::seed_from_u64(12042);
        let mut search = SprBands::default();
        // Small gappy proteins can afford a wider sample per radius.
        let limit = if self.n < 100 {
            512
        } else {
            (self.n / 4).clamp(48, 128)
        };
        let mut accepted = 0;
        while let Some((lo, hi)) = search.next_band() {
            let mut candidates = self.spr_band(lo, hi, limit, &mut rng);
            let estimates = rank(self, &mut candidates);
            assert_eq!(estimates.len(), candidates.len());
            let mut order: Vec<_> = (0..estimates.len())
                .filter(|&i| estimates[i].is_finite())
                .collect();
            order.sort_by(|&i, &j| estimates[j].total_cmp(&estimates[i]));
            let mut best = None;
            let mut high = *score;
            for i in order.into_iter().take(8) {
                let (trial, cut) = &mut candidates[i];
                refit(trial, *cut);
                let value = evaluate(trial);
                if value.is_finite() && value > high + 1e-6 {
                    best = Some(i);
                    high = value;
                }
            }
            search.advance(best.is_some());
            if let Some(i) = best {
                *self = candidates.swap_remove(i).0;
                *score = high;
                accepted += 1;
            }
        }
        accepted
    }

    // Prune u--v at u. Suppress u by joining its two remaining neighbours.
    // Reuse u to subdivide a target edge in the retained component only.
    pub fn spr_band(
        &self,
        min_depth: usize,
        radius: usize,
        limit: usize,
        rng: &mut impl rand::Rng,
    ) -> Vec<(Self, usize)> {
        // A depth-12 walk visits many vertices repeatedly. Build ordered
        // neighbor lists once, preserving the original sampling order.
        let mut adj = vec![Vec::new(); 2 * self.n - 2];
        for (i, e) in self.edges.iter().enumerate() {
            let [a, b] = e.ends;
            adj[a].push((b, i));
            adj[b].push((a, i));
        }
        let mut seen = 0usize;
        let mut out = Vec::new();
        for u in self.n..(2 * self.n - 2) {
            for &(v, cut) in &adj[u] {
                let mut retained = adj[u].iter().copied().filter(|&(w, _)| w != v);
                let (a, join) = retained.next().unwrap();
                let (b, spare) = retained.next().unwrap();
                let mut stack = vec![(a, u, 1), (b, u, 1)];
                while let Some((x, parent, depth)) = stack.pop() {
                    for &(y, target) in &adj[x] {
                        if y == parent {
                            continue;
                        }
                        if depth < radius {
                            stack.push((y, x, depth + 1));
                        }
                        if depth < min_depth {
                            continue;
                        }
                        // Reservoir sampling before cloning keeps memory independent of radius.
                        seen += 1;
                        let slot = if seen <= limit {
                            seen - 1
                        } else {
                            rng.gen_range(0..seen)
                        };
                        if slot >= limit {
                            continue;
                        }
                        let mut t = self.clone();
                        t.edges[join] = Edge {
                            ends: [a, b],
                            length: (self.edges[join].length + self.edges[spare].length).min(10.),
                        };
                        let half = (self.edges[target].length / 2.).max(1e-7);
                        t.edges[spare] = Edge {
                            ends: [x, u],
                            length: half,
                        };
                        t.edges[target] = Edge {
                            ends: [u, y],
                            length: half,
                        };
                        if slot == out.len() {
                            out.push((t, cut))
                        } else {
                            out[slot] = (t, cut)
                        }
                    }
                }
            }
        }
        out
    }
}

#[test]
fn batch_rescores_and_falls_back_to_best_single() {
    let n = 12;
    let tree = Tree::nj(
        (0..n)
            .map(|i| (0..n).map(|j| if i == j { 0. } else { 1. }).collect())
            .collect(),
    );
    let edges: Vec<_> = (0..tree.edges.len())
        .filter(|&e| !tree.around(e).is_empty())
        .collect();
    let first = edges[0];
    let last = *edges
        .iter()
        .find(|&&e| {
            tree.local_edges(e)
                .iter()
                .all(|i| !tree.local_edges(first).contains(i))
        })
        .unwrap();
    let single = tree.around(first)[0].0.signature();
    let original = tree.signature();
    let ranks = || {
        vec![
            Nni::new(first, 0, 0.2, 3.),
            Nni::new(first, 1, 0.2, 2.),
            Nni::new(last, 0, 0.2, 1.),
        ]
    };
    for joint in [0.5, 4., f64::NAN] {
        let calls = std::cell::Cell::new(0);
        let mut score = 0.;
        let best = tree
            .batch_nni(
                ranks(),
                32,
                &mut score,
                |_, e| if e == first { 2. } else { 1. },
                |t| {
                    calls.set(calls.get() + 1);
                    let sig = t.signature();
                    assert_eq!(sig.len(), n - 3);
                    assert_ne!(sig, original);
                    if sig == single {
                        2.
                    } else {
                        joint
                    }
                },
            )
            .unwrap();
        assert_eq!(calls.get(), 2);
        assert_eq!(score, if joint > 2. { joint } else { 2. });
        assert_ne!(best.signature() == single, joint > 2.);
    }
    let mut score = 0.;
    assert!(tree
        .batch_nni(ranks(), 32, &mut score, |_, _| 1., |_| -1.)
        .is_none());
    assert_eq!(score, 0.);
}

#[derive(Default)]
struct SprBands {
    index: usize,
    rounds: usize,
}
impl SprBands {
    fn next_band(&self) -> Option<(usize, usize)> {
        if self.rounds >= 8 {
            return None;
        }
        [(2, 2), (3, 4), (5, 8), (9, 12)].get(self.index).copied()
    }
    fn advance(&mut self, improved: bool) {
        self.rounds += 1;
        self.index = if improved { 0 } else { self.index + 1 };
    }
}

#[test]
fn adaptive_radius_exhaustion_and_restart() {
    let mut bands = SprBands::default();
    for (lo, hi) in [(2, 2), (3, 4), (5, 8), (9, 12)] {
        assert_eq!(bands.next_band(), Some((lo, hi)));
        bands.advance(false);
    }
    assert!(bands.next_band().is_none());
    let mut bands = SprBands::default();
    for _ in 0..4 {
        assert_eq!(bands.next_band(), Some((2, 2)));
        bands.advance(false);
        assert_eq!(bands.next_band(), Some((3, 4)));
        bands.advance(true);
    }
    assert!(bands.next_band().is_none());
}

#[test]
fn adaptive_search_only_commits_verified_improvements() {
    use std::cell::Cell;
    let n = 100;
    let tree = Tree::nj(
        (0..n)
            .map(|i| (0..n).map(|j| if i == j { 0. } else { 1. }).collect())
            .collect(),
    );
    let mut trial = tree.clone();
    let mut score = 0.;
    let rounds = Cell::new(0);
    let accepted = trial.adaptive_spr(
        &mut score,
        |_, moves| {
            rounds.set(rounds.get() + 1);
            assert!(moves.len() <= 48);
            for (t, _) in moves.iter().take(2) {
                assert_eq!(t.edges.len(), 2 * n - 3);
                assert!(t
                    .edges
                    .iter()
                    .all(|e| e.length.is_finite() && e.length > 0.));
                assert_eq!(t.signature().len(), n - 3);
                let mut ids = Vec::new();
                t.leaves(n, usize::MAX, &mut ids);
                ids.sort_unstable();
                assert_eq!(ids, (0..n).collect::<Vec<_>>());
            }
            vec![10.; moves.len()]
        },
        |_, _| {},
        |_| if rounds.get() == 2 { 1. } else { f64::NAN },
    );
    assert_eq!((accepted, score, rounds.get()), (1, 1., 6));
    let before = trial.signature();
    assert_ne!(before, tree.signature());
    assert_eq!(
        trial.adaptive_spr(
            &mut score,
            |_, m| vec![99.; m.len()],
            |_, _| {},
            |_| 1. + 1e-8
        ),
        0
    );
    assert_eq!(trial.signature(), before);
    assert_eq!(score, 1.);
}

#[test]
fn sorted_q_search_matches_exhaustive_splits() {
    use rand::{Rng, SeedableRng};
    let mut rng = rand::rngs::StdRng::seed_from_u64(13042);
    for n in [5, 17, 64, 129] {
        let mut d = vec![vec![0.; n]; n];
        for i in 0..n {
            for j in 0..i {
                let value = rng.gen_range(0.01..2.);
                d[i][j] = value;
                d[j][i] = value;
            }
        }
        let dense = Tree::dense_nj(d.clone());
        let sorted = Tree::sorted_nj(d);
        assert_eq!(dense.signature(), sorted.signature());
        assert_eq!(sorted.edges.len(), 2 * n - 3);
        assert!(sorted
            .edges
            .iter()
            .all(|e| e.length.is_finite() && e.length > 0.));
    }
}
