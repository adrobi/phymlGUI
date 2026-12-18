//! Empirical 20-state amino-acid exchangeability matrices (PAML/QMaker format).

pub const AA_AUTO: [&str; 3] = ["LG", "WAG", "POISSON"];
pub const AA_ALL: [&str; 9] = [
    "LG", "WAG", "POISSON", "LGWAG", "JTT", "VT", "MTREV", "CPREV", "Q.PFAM",
];

pub fn normalize_base(base: &str) -> String {
    match base.to_ascii_uppercase().as_str() {
        "MTREV" => "MTREV".into(),
        "CPREV" => "CPREV".into(),
        "Q.PFAM" => "Q.PFAM".into(),
        other => other.into(),
    }
}

pub fn is_protein_base(base: &str) -> bool {
    let upper = normalize_base(base);
    AA_ALL.contains(&upper.as_str())
}

pub fn load_table(name: &str) -> Option<(Vec<f64>, Vec<f64>)> {
    let text = match name {
        "LG" => include_str!("../../matrices/lg.dat"),
        "WAG" => include_str!("../../matrices/wag.dat"),
        "JTT" => include_str!("../../matrices/jtt.dat"),
        "VT" => include_str!("../../matrices/vt.dat"),
        "MTREV" => include_str!("../../matrices/mtrev.dat"),
        "CPREV" => include_str!("../../matrices/cprev.dat"),
        "Q.PFAM" => include_str!("../../matrices/qpfam.dat"),
        _ => return None,
    };
    let mut r: Vec<f64> = text
        .split_whitespace()
        .take(210)
        .map(|x| x.parse().expect("valid matrix float"))
        .collect();
    assert_eq!(r.len(), 210, "matrix {name} must contain 210 floats");
    let pi = r.split_off(190);
    Some((pi, r))
}

/// Load Quang et al. (2008) C10, C20, or C60 empirical profile mixtures:
/// returns `Vec<(weight, [f64; 20])>` normalized so weights and each profile sum to 1.
pub fn load_profiles(name: &str) -> Option<Vec<(f64, Vec<f64>)>> {
    let text = match name {
        "C10" => include_str!("../../matrices/c10.dat"),
        "C20" => include_str!("../../matrices/c20.dat"),
        "C60" => include_str!("../../matrices/c60.dat"),
        _ => return None,
    };
    let mut out = Vec::new();
    let mut w_sum = 0.0;
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        let nums: Vec<f64> = line
            .split_whitespace()
            .map(|x| x.parse().expect("valid profile float"))
            .collect();
        assert_eq!(nums.len(), 21, "profile line must have weight + 20 freqs");
        let w = nums[0];
        let mut pi = nums[1..].to_vec();
        let s: f64 = pi.iter().sum();
        for v in &mut pi {
            *v /= s;
        }
        w_sum += w;
        out.push((w, pi));
    }
    for (w, _) in &mut out {
        *w /= w_sum;
    }
    Some(out)
}
