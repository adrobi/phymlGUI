//! Empirical 20-state amino-acid exchangeability matrices (PAML/QMaker format).
use std::sync::OnceLock;

pub const AA_AUTO: [&str; 3] = ["LG", "WAG", "POISSON"];
pub const AA_ALL: [&str; 9] = [
    "LG", "WAG", "POISSON", "LGWAG", "JTT", "VT", "MTREV", "CPREV", "Q.PFAM",
];

static CUSTOM_TABLE: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();

pub fn parse_paml_table(text: &str, name: &str) -> Result<(Vec<f64>, Vec<f64>), String> {
    let mut r: Vec<f64> = Vec::with_capacity(210);
    for tok in text.split_whitespace() {
        if let Ok(v) = tok.parse::<f64>() {
            if v.is_finite() && v >= 0.0 {
                r.push(v);
                if r.len() == 210 {
                    break;
                }
            }
        }
    }
    if r.len() != 210 {
        return Err(format!(
            "matrix {name} must contain 210 non-negative PAML floats (190 lower-triangle + 20 frequencies), found {}",
            r.len()
        ));
    }
    let pi = r.split_off(190);
    if pi.iter().sum::<f64>() <= 0.0 {
        return Err(format!("matrix {name} has zero equilibrium frequency sum"));
    }
    Ok((pi, r))
}

pub fn load_custom_file(path: &str) -> Result<(), String> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("failed to read --matrix '{path}': {e}"))?;
    let table = parse_paml_table(&text, path)?;
    let _ = CUSTOM_TABLE.set(table);
    Ok(())
}

pub fn has_custom_table() -> bool {
    CUSTOM_TABLE.get().is_some()
}

pub fn normalize_base(base: &str) -> String {
    match base.to_ascii_uppercase().as_str() {
        "JC" => "JC69".into(),
        "K2P" => "K80".into(),
        "HKY" => "HKY85".into(),
        "TN" => "TN93".into(),
        "K3P" => "K81".into(),
        "K3PU" | "K81UF" => "K81UF".into(),
        "MTREV" => "MTREV".into(),
        "CPREV" => "CPREV".into(),
        "Q.PFAM" => "Q.PFAM".into(),
        "CUSTOM" => "CUSTOM".into(),
        other => other.into(),
    }
}

pub fn is_protein_base(base: &str) -> bool {
    let upper = normalize_base(base);
    upper == "CUSTOM" || AA_ALL.contains(&upper.as_str())
}

pub fn load_table(name: &str) -> Option<(Vec<f64>, Vec<f64>)> {
    if name == "CUSTOM" {
        return CUSTOM_TABLE.get().cloned();
    }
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
    Some(parse_paml_table(text, name).expect("valid embedded matrix"))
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
