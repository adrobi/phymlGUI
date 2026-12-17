use super::*;

// Keep global SPR intact. Spend additional sweeps on two suspect edges,
// testing both NNI resolutions even when only one has strong site support.
pub(super) fn refine(tree: &mut Tree, blocks: &[Block], score: &mut f64) {
    let conflict = crate::signal::conflicts(tree, &blocks[0].data);
    let moves = rank_nni(tree, blocks);
    let mut edges = Vec::new();
    for pair in moves.as_chunks::<2>().0 {
        let e = pair[0].edge;
        debug_assert_eq!(e, pair[1].edge);
        let gap = (*score - pair[0].score.max(pair[1].score)).max(0.);
        let priority = 1. / (1. + gap) + conflict[e];
        edges.push((priority, e));
    }
    edges.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut best = None;
    for (_, edge) in edges.into_iter().take(2) {
        for (mut candidate, _) in tree.around(edge) {
            sweep(&mut candidate, blocks);
            let value = blocks.iter().map(|b| b.score(&candidate)).sum::<f64>();
            if value.is_finite() && value > *score + 1e-8 {
                *score = value;
                best = Some(candidate);
            }
        }
    }
    if let Some(t) = best {
        *tree = t;
    }
}

#[derive(Default)]
pub(super) struct Ensemble {
    members: Vec<(Tree, f64, usize)>,
    keys: Vec<Vec<usize>>,
    stagnant: usize,
}

impl Ensemble {
    pub(super) fn record(&mut self, tree: &Tree, value: f64, high: f64) {
        let key = topology_key(tree);
        self.stagnant = if value > high + 1e-6 {
            0
        } else {
            self.stagnant + 1
        };
        if let Some(i) = self.keys.iter().position(|k| k == &key) {
            let (t, s, n) = &mut self.members[i];
            *n += 1;
            if value > *s {
                *s = value;
                *t = tree.clone();
            }
        } else {
            self.keys.push(key);
            self.members.push((tree.clone(), value, 1));
        }
    }

    pub(super) fn converged(&self) -> bool {
        self.stagnant >= 2
            || (self.members.len() == 1 && self.members[0].2 >= 2 && self.stagnant > 0)
    }

    pub(super) fn write(
        &self,
        prefix: &str,
        names: &[String],
        stats: &mut String,
        limit: usize,
    ) -> Result<(), Box<dyn std::error::Error>> {
        let mut members: Vec<_> = self.members.iter().collect();
        members.sort_by(|a, b| b.1.total_cmp(&a.1));
        let mut support = Supports::new();
        for (t, _, _) in &members {
            for split in t.splits() {
                *support.entry(split).or_default() += 1;
            }
        }
        let mut list = String::new();
        let mut table = String::from("rank\tlnL\tstarts\tRF_sum\n");
        let mut medoid = (usize::MAX, 0);
        for (i, (t, score, count)) in members.iter().enumerate() {
            let distance = 2 * t
                .splits()
                .iter()
                .map(|s| members.len() - support[s])
                .sum::<usize>();
            medoid = medoid.min((distance, i));
            writeln!(list, "{}", t.newick(names, &Supports::new(), 0))?;
            writeln!(table, "{}\t{score:.10}\t{count}\t{distance}", i + 1)?;
        }
        writeln!(
            stats,
            "guided=true\nmax_starts={limit}\nunique_topologies={}\nmedoid_rank={}",
            members.len(),
            medoid.1 + 1
        )?;
        fs::write(format!("{prefix}.ensemble.nwk"), list)?;
        fs::write(format!("{prefix}.ensemble.tsv"), table)?;
        fs::write(
            format!("{prefix}.medoid.nwk"),
            members[medoid.1].0.newick(names, &support, members.len()),
        )?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn sample() -> Alignment {
        Alignment::read(
            ">a\nARNDTW\n>b\nVRNDCW\n>c\nGYNDGA\n>d\nYYNDCQ\n>e\nCYNDGE\n>f\nARNDFL",
            true,
        )
        .unwrap()
    }

    #[test]
    fn mixture_averages_site_probabilities_before_logs() {
        let a = sample();
        let data = a.patterns(0);
        let tree = data.start_states(20);
        for suffix in ["", "+G4", "+I+G4"] {
            let b = Block::new(&format!("LGWAG{suffix}"), a.patterns(0));
            let mut expected = 0.;
            for (col, w) in &data.columns {
                let probability = |model: &str| {
                    Block::new(
                        &format!("{model}{suffix}"),
                        Patterns {
                            n: data.n,
                            columns: vec![(col.clone(), 1)],
                        },
                    )
                    .score(&tree)
                    .exp()
                };
                expected += *w as f64 * ((probability("LG") + probability("WAG")) * 0.5).ln();
            }
            assert!((b.score(&tree) - expected).abs() < 1e-8);
            let mut slots = cache(std::slice::from_ref(&b), 1);
            for e in 0..tree.edges.len() {
                let terms = b.terms(&tree, e, &mut slots[0]);
                assert!((b.eval(&terms, tree.edges[e].length) - expected).abs() < 1e-8);
            }
        }
    }

    #[test]
    fn converged_starts_and_duplicate_replacement() {
        let tree = sample().patterns(0).start_states(20);
        let mut ensemble = Ensemble::default();
        ensemble.record(&tree, -5., f64::NEG_INFINITY);
        assert!(!ensemble.converged());
        ensemble.record(&tree, -4., -5.);
        assert!(!ensemble.converged());
        ensemble.record(&tree, -6., -4.);
        assert!(ensemble.converged());
        assert_eq!(ensemble.members[0].1, -4.);
        assert_eq!(ensemble.members[0].2, 3);
        let mut varied = Ensemble::default();
        varied.record(&tree, -4., f64::NEG_INFINITY);
        for (i, (other, _)) in tree.neighbors().into_iter().take(2).enumerate() {
            varied.record(&other, -5., -4.);
            assert_eq!(varied.converged(), i == 1);
        }
        assert_eq!(varied.members.len(), 3);
    }

    #[test]
    fn discordance_tracks_quartets_and_missing_information() {
        let a = Alignment::read(">a\nAAAA\n>b\nAAAA\n>c\nCCCC\n>d\nCCCC", true).unwrap();
        let data = a.patterns(0);
        let tree = data.start_states(20);
        let conflicts = |t: &Tree| crate::signal::conflicts(t, &data).into_iter().sum::<f64>();
        assert_eq!(conflicts(&tree), 0.);
        for (other, _) in tree.neighbors() {
            assert_eq!(conflicts(&other), 0.5);
        }
        let missing = Patterns {
            n: 4,
            columns: vec![(vec![1, 1, 2, (1 << 20) - 1], 99)],
        };
        assert_eq!(
            crate::signal::conflicts(&tree, &missing)
                .iter()
                .sum::<f64>(),
            0.
        );
    }
}
