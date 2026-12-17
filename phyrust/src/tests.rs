use super::*;
use crate::{ml::Model, tree::Tree};

#[test]
fn invalid_alignment() {
    for bad in [
        ">a\nAC\n>b\nA\n>c\nTC\n>d\nTT",
        ">a\nAA\n>a\nAA\n>c\nTT\n>d\nTT",
        "4 1\na A\nb C\nc G\nd !",
        "4 1\na A\nb C\nc G\nd ?",
    ] {
        assert!(Alignment::parse(bad).is_err());
    }
}
#[test]
fn additive_quartet() {
    let t = Tree::nj(vec![
        vec![0., 2., 6., 6.],
        vec![2., 0., 6., 6.],
        vec![6., 6., 0., 2.],
        vec![6., 6., 2., 0.],
    ]);
    assert_eq!(t.splits(), vec![vec![0, 1]]);
    assert!((t.edges.iter().map(|e| e.length).sum::<f64>() - 8.).abs() < 1e-8);
    assert_eq!(t.neighbors().len(), 2);
}
#[test]
fn transition_and_root() {
    let a = Alignment::parse(">a\nACGT\n>b\nTCAT\n>c\nAGGT\n>d\nCCGT").unwrap();
    let data = a.patterns(0);
    let tree = data.start();
    for name in ["JC69", "K80", "HKY85", "GTR"] {
        let m = Model::new(name, &data);
        let p = m.transition(0.7);
        for i in 0..4 {
            assert!((p.row(i).sum() - 1.).abs() < 1e-10);
            for j in 0..4 {
                assert!((m.pi[i] * p[(i, j)] - m.pi[j] * p[(j, i)]).abs() < 1e-10);
            }
        }
        if name == "JC69" {
            assert!((p[(0, 0)] - 0.25 - 0.75 * (-2.8f64 / 3.).exp()).abs() < 1e-10);
        }
        let score = tree.score(&data, &m, 4);
        assert!((tree.score(&data, &m, 5) - score).abs() < 1e-9);
        let (_, _, best, _) = search(&data, name, 1, false);
        assert!(best >= score - 1e-9);
    }
}

#[test]
fn gamma_means_and_mixture_scaling() {
    let means = crate::ml::gamma_means(1.);
    for (actual, expected) in means
        .iter()
        .zip([0.1369537826, 0.4767518562, 1.0, 2.3862943611])
    {
        assert!((actual - expected).abs() < 1e-8, "{actual} vs {expected}");
    }
    let data = Alignment::parse(">a\nACGT\n>b\nTCAT\n>c\nAGGT\n>d\nCCGT")
        .unwrap()
        .patterns(0);
    let tree = data.start();
    for name in ["JC69+I", "K80+G4", "HKY85+I+G4", "GTR+G4"] {
        let model = Model::new(name, &data);
        let classes = model.classes();
        assert!((classes.iter().map(|(r, w)| r * w).sum::<f64>() - 1.).abs() < 1e-10);
        assert!((classes.iter().map(|(_, w)| w).sum::<f64>() - 1.).abs() < 1e-10);
        assert!((tree.score(&data, &model, 4) - tree.score(&data, &model, 5)).abs() < 1e-8);
    }
}

#[test]
fn spr_preserves_binary_tree_and_moves_beyond_nni() {
    let d =
        Alignment::parse(">a\nAAAA\n>b\nAAAT\n>c\nATTT\n>d\nTTTT\n>e\nCTTT\n>f\nCCCT\n>g\nCCCC")
            .unwrap()
            .patterns(0);
    let tree = d.start();
    let nni = tree.neighbors();
    use rand::SeedableRng;
    let moves = tree.spr_band(2, 3, usize::MAX, &mut rand::rngs::StdRng::seed_from_u64(42));
    assert!(moves
        .iter()
        .any(|(t, _)| !nni.iter().any(|(u, _)| u.signature() == t.signature())));
    for (t, e) in moves {
        assert_eq!(t.edges.len(), 11);
        assert_ne!(t.signature(), tree.signature());
        assert!(e < t.edges.len());
        let mut leaves = Vec::new();
        t.leaves(t.n, usize::MAX, &mut leaves);
        leaves.sort_unstable();
        assert_eq!(leaves, (0..7).collect::<Vec<_>>());
        for u in 7..12 {
            assert_eq!(t.children(u, usize::MAX).count(), 3);
        }
    }
}

#[test]
fn selection_counts_sites_and_empirical_frequencies() {
    let c = selection::Criteria::new("HKY85+I+G4", 6, 40, -120.);
    assert_eq!(c.k, 15);
    assert_eq!(c.aic, 270.);
    assert_eq!(c.aicc, Some(290.));
    assert!((c.bic - 295.333191811709).abs() < 1e-8);
    assert_eq!(selection::Criteria::new("JC69", 4, 6, -3.).aicc, None);
}

#[test]
fn accelerated_sweep_matches_full_recomputation() {
    let d = Alignment::parse(
        ">a\nTTGTACGTA\n>b\nTAGTAAATA\n>c\nCAGCCTGTA\n>d\nGGCCTTAAC\n>e\nNTCGAACGG\n>f\nACCTGGACT",
    )
    .unwrap()
    .patterns(0);
    for name in ["JC69", "HKY85+I+G4", "GTR+G4"] {
        let model = Model::new(name, &d);
        let mut tree = d.start();
        let mut direct = tree.clone();
        for _ in 0..2 {
            tree.sweep_mode(&d, &model, true);
            direct.sweep_mode(&d, &model, false);
            let s_fast = tree.score(&d, &model, d.n);
            let s_ref = direct.score(&d, &model, d.n);
            assert!(
                (s_fast - s_ref).abs() < 1e-8,
                "{name}: fast={s_fast} vs ref={s_ref}"
            );
            for (idx, (a, b)) in tree.edges.iter().zip(&direct.edges).enumerate() {
                if a.length < 5. && b.length < 5. {
                    assert!(
                        (a.length - b.length).abs() < 1e-4,
                        "{name} edge {idx}: fast={} vs ref={}",
                        a.length,
                        b.length
                    );
                }
            }
        }
    }
}

#[test]
fn adaptive_moves_are_bounded_and_reproducible() {
    use rand::{rngs::StdRng, SeedableRng};
    let d =
        Alignment::parse(">a\nAAAA\n>b\nAAAT\n>c\nATTT\n>d\nTTTT\n>e\nCTTT\n>f\nCCCT\n>g\nCCCC")
            .unwrap()
            .patterns(0);
    let tree = d.start();
    let sample = || {
        tree.spr_band(2, 4, 5, &mut StdRng::seed_from_u64(42))
            .into_iter()
            .map(|(t, _)| t.signature())
            .collect::<Vec<_>>()
    };
    assert_eq!(sample().len(), 5);
    assert_eq!(sample(), sample());
    assert!(tree
        .spr_band(7, 8, 10, &mut StdRng::seed_from_u64(42))
        .is_empty());
    let mut radius = ml::Radius::default();
    assert_eq!(radius.band(), (2, 2));
    assert!(radius.advance(false));
    assert_eq!(radius.band(), (3, 3));
    assert!(radius.advance(true));
    assert_eq!(radius.band(), (2, 2));
    assert!(radius.advance(false));
    assert!(radius.advance(false));
    assert!(!radius.advance(false));
}

#[test]
fn local_refit_and_escape_keep_best_likelihood() {
    let d = Alignment::parse(
        ">a\nTTGTACGTA\n>b\nTAGTAAATA\n>c\nCAGCCTGTA\n>d\nGGCCTTAAC\n>e\nNTCGAACGG\n>f\nACCTGGACT",
    )
    .unwrap()
    .patterns(0);
    let m = Model::new("JC69", &d);
    let (mut t, edge) = d.start().neighbors().pop().unwrap();
    let before = t.score(&d, &m, d.n);
    let score = t.refit_local(&d, &m, edge);
    assert!(score >= before - 1e-8);
    assert!((score - t.score(&d, &m, d.n)).abs() < 1e-8);
    let run = |threads| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| search(&d, "JC69", 1, true))
    };
    let a = run(1);
    let b = run(3);
    assert_eq!(a.0.signature(), b.0.signature());
    assert_eq!(a.2, b.2);
    assert!(a.2 >= d.start().score(&d, &m, d.n) - 1e-8);
}

#[test]
fn additional_models_have_correct_constraints() {
    let d = Alignment::parse(">a\nAAAA\n>b\nAAAT\n>c\nATGT\n>d\nTTCT")
        .unwrap()
        .patterns(0);
    for (name, k) in [("F81", 8), ("TN93", 10)] {
        assert!(parse_model(&format!("{name}+I+G4")).is_ok());
        let m = Model::new(name, &d);
        assert!(m.pi[0] > 0.25);
        assert_eq!(selection::Criteria::new(name, 4, 50, -10.).k, k);
        let (_, fit, _, _) = search(&d, name, 1, false);
        for i in [0, 2, 3, 5] {
            assert_eq!(fit.rates[i], 1.);
        }
        if name == "F81" {
            assert_eq!(fit.rates, [1.; 6]);
        }
    }
}

#[test]
fn five_subtrees_cover_all_resolutions() {
    let t = Alignment::parse(">a\nAAAA\n>b\nAAAT\n>c\nATGT\n>d\nTTCT\n>e\nTTTT")
        .unwrap()
        .patterns(0)
        .start();
    let mut signatures = std::collections::BTreeSet::from([t.signature()]);
    for (other, _, _, _) in t.paired() {
        assert!(signatures.insert(other.signature()));
    }
    assert_eq!(signatures.len(), 15);
}
