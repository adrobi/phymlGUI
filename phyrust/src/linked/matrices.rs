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
