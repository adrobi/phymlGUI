// Shared branch lengths, separate reversible generators. Sites are one-based in files.
use crate::{
    data::{Alignment, Patterns},
    ml::{maximize, maximize_local},
    selection::Criteria,
    tree::{Nni, Supports, Tree},
    Args,
};
use nalgebra::{DMatrix as Mat, DVector as DVec};
type VecD = DVec<f64>;
use rand::{rngs::StdRng, Rng, SeedableRng};
use rayon::prelude::*;
use std::{
    collections::{BTreeMap, HashSet},
    fmt::Write,
    fs, io,
    time::Instant,
};

mod diagnostics;
mod guided;
pub(crate) mod matrices;
pub(crate) mod support;

pub fn write_composition_public(path: &str, a: &Alignment, states: usize) -> io::Result<usize> {
    diagnostics::write_composition(path, a, states)
}

pub(crate) struct PmsfGuide {
    pub tree: Tree,
    pub freqs: Vec<[f64; 20]>,
    pub alpha: Option<f64>,
    pub pinv: Option<f64>,
    pub freerate: Option<Vec<(f64, f64)>>,
    pub mixture_weights: Option<Vec<f64>>,
}

pub(crate) fn fit_guide_for_pmsf(
    data: &Patterns,
    base_model: &str,
    mixture_model: &str,
) -> PmsfGuide {
    let mut base_blocks = vec![Block::new(base_model, data.clone())];
    let mut tree = data.start_states(20);
    let mut score = f64::NEG_INFINITY;
    for pass in 0..8 {
        let old = score;
        base_blocks[0].update(&tree);
        score = sweep(&mut tree, &base_blocks);
        if let Some(other) = nni(&tree, &base_blocks, &mut score) {
            tree = other;
        }
        if pass > 0 && score - old < 1e-4 {
            break;
        }
    }
    sweep(&mut tree, &base_blocks);

    let mut mix = Block::new(mixture_model, data.clone());
    if let Some(al) = base_blocks[0].alpha {
        mix.alpha = Some(al);
    }
    if let Some(p) = base_blocks[0].pinv {
        mix.pinv = Some(p);
    }
    if let Some(fr) = &base_blocks[0].freerate {
        mix.freerate = Some(fr.clone());
    }
    mix.update(&tree);
    let freqs = mix.posterior_site_frequencies(&tree);
    let mixture_weights = mix
        .opt_weights
        .then(|| mix.kernels.iter().map(|&(_, w)| w).collect());
    PmsfGuide {
        tree,
        freqs,
        alpha: mix.alpha,
        pinv: mix.pinv,
        freerate: mix.freerate,
        mixture_weights,
    }
}

const DNA_AUTO: [&str; 6] = ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"];
const DNA: [&str; 12] = [
    "JC69", "K80", "F81", "HKY85", "K81", "K81UF", "TN93", "TIM2", "TIM3", "TVM", "SYM", "GTR",
];
fn candidates(aa: bool) -> Vec<String> {
    let bases: &[&str] = if aa { &matrices::AA_AUTO } else { &DNA_AUTO };
    let freqs: &[&str] = if aa { &["", "+F"] } else { &[""] };
    bases
        .iter()
        .flat_map(|base| {
            freqs.iter().flat_map(move |freq| {
                ["", "+I", "+G4", "+I+G4"].map(|suffix| format!("{base}{freq}{suffix}"))
            })
        })
        .collect()
}
pub fn protein(name: &str) -> bool {
    let base = name.split('+').next().unwrap_or("");
    matrices::is_protein_base(base)
}

fn freerate_count(model: &str) -> Option<usize> {
    for part in model.split('+').skip(1) {
        if let Some(rest) = part.strip_prefix('R') {
            if let Ok(k) = rest.parse::<usize>() {
                return Some(k);
            }
        }
    }
    None
}

// Accept modifiers in any order, but never silently ignore a duplicate or conflict.
pub fn canonical(name: &str) -> Result<String, String> {
    let mut fields = name.split('+');
    let raw_base = fields.next().unwrap();
    let base = matrices::normalize_base(raw_base);
    let mut seen = HashSet::new();
    let mut r_mod: Option<&str> = None;
    let mut c_mod: Option<&str> = None;
    for raw_mod in fields {
        let modifier = match raw_mod.to_ascii_uppercase().as_str() {
            "F" => "F",
            "FO" => "FO",
            "I" => "I",
            "G4" => "G4",
            "R2" => "R2",
            "R3" => "R3",
            "R4" => "R4",
            "C10" => "C10",
            "C20" => "C20",
            "C60" => "C60",
            "W" => "W",
            "PMSF" => "PMSF",
            _ => return Err(format!("invalid modifier in {name}")),
        };
        if !seen.insert(modifier) {
            return Err(format!("invalid modifier in {name}"));
        }
        if modifier.starts_with('R') {
            if r_mod.is_some() {
                return Err(format!("conflicting FreeRate modifiers in {name}"));
            }
            r_mod = Some(modifier);
        }
        if modifier.starts_with('C') {
            if c_mod.is_some() {
                return Err(format!("conflicting profile mixture modifiers in {name}"));
            }
            c_mod = Some(modifier);
        }
    }
    if r_mod.is_some() && seen.contains("G4") {
        return Err(format!("cannot combine +G4 and +R in {name}"));
    }
    if seen.contains("F") && seen.contains("FO") {
        return Err(format!("cannot combine +F and +FO in {name}"));
    }
    if base == "LGWAG" && seen.contains("FO") {
        return Err(format!("cannot combine LGWAG with +FO in {name}"));
    }
    if c_mod.is_some() {
        if !matrices::is_protein_base(&base) || base == "LGWAG" {
            return Err(format!(
                "profile mixture +C10/+C20/+C60 requires a single protein matrix in {name}"
            ));
        }
        if seen.contains("F") || seen.contains("FO") {
            return Err(format!(
                "cannot combine +C10/+C20/+C60 with +F/+FO in {name}"
            ));
        }
    }
    if seen.contains("W") && c_mod.is_none() && base != "LGWAG" {
        return Err(format!(
            "mixture weight optimization +W requires +C10/+C20/+C60 or LGWAG in {name}"
        ));
    }
    if seen.contains("PMSF") && c_mod.is_none() {
        return Err(format!(
            "PMSF approximation +PMSF requires +C10/+C20/+C60 in {name}"
        ));
    }
    let mut model = if DNA.contains(&base.as_str()) && (seen.remove("F") || seen.contains("FO")) {
        match base.as_str() {
            "JC69" => "F81",
            "K80" => "HKY85",
            "K81" => "K81UF",
            "SYM" => "GTR",
            other => other,
        }
        .to_string()
    } else {
        base
    };
    for modifier in [
        "C10", "C20", "C60", "W", "F", "FO", "I", "G4", "R2", "R3", "R4", "PMSF",
    ] {
        if seen.contains(modifier) {
            model.push('+');
            model.push_str(modifier);
        }
    }
    Ok(model)
}
fn auto_criterion(s: &str) -> Option<(bool, &'static str)> {
    match s {
        "AUTO-BIC" => Some((false, "BIC")),
        "AUTO-AIC" => Some((false, "AIC")),
        "AUTO-AICc" => Some((false, "AICc")),
        "AUTO-FULL" | "AUTO-FULL-BIC" => Some((true, "BIC")),
        "AUTO-FULL-AIC" => Some((true, "AIC")),
        "AUTO-FULL-AICc" => Some((true, "AICc")),
        _ => None,
    }
}
fn automatic(s: &str) -> bool {
    auto_criterion(s).is_some()
}
fn parameters(model: &str) -> usize {
    let base = model.split('+').next().unwrap();
    let n = match base {
        "K80" => 1,
        "K81" => 2,
        "F81" => 3,
        "HKY85" => 4,
        "K81UF" | "TN93" | "SYM" => 5,
        "TIM2" | "TIM3" => 6,
        "TVM" => 7,
        "GTR" => 8,
        _ => 0,
    };
    let fr = freerate_count(model).map(|k| 2 * k - 2).unwrap_or(0);
    let mix_w = if model.contains("+W") {
        if model.contains("+C60") {
            59
        } else if model.contains("+C20") {
            19
        } else if model.contains("+C10") {
            9
        } else if base == "LGWAG" {
            1
        } else {
            0
        }
    } else {
        0
    };
    let aa_freq = if protein(model) && model.split('+').skip(1).any(|m| m == "F" || m == "FO") {
        19
    } else {
        0
    };
    n + aa_freq
        + usize::from(model.contains("+I"))
        + usize::from(model.contains("+G4"))
        + fr
        + mix_w
}

#[derive(Clone)]
struct Part {
    name: String,
    model: String,
    sites: Vec<usize>,
}
fn parse(text: &str, n: usize) -> Result<Vec<Part>, String> {
    let mut parts = vec![];
    let mut covered = vec![false; n];
    let mut names = HashSet::new();
    for line in text.trim_start_matches('\u{feff}').lines() {
        let line = line.split('#').next().unwrap().trim();
        if line.is_empty() {
            continue;
        }
        let (head, ranges) = line
            .split_once('=')
            .ok_or("expected MODEL, name = start-end")?;
        let (model, name) = head.split_once(',').ok_or("missing partition name")?;
        let mut model = canonical(&model.trim().to_uppercase())?;
        if model == "AUTO-AICC" {
            model = "AUTO-AICc".into();
        } else if model == "AUTO-FULL-AICC" {
            model = "AUTO-FULL-AICc".into();
        }
        let name = name.trim();
        let base = model.split('+').next().unwrap();
        if !protein(&model) && !automatic(&model) && !DNA.contains(&base) {
            return Err(format!("unsupported partition model {model}"));
        }
        if name.is_empty()
            || !name
                .chars()
                .all(|c| c.is_alphanumeric() || "_.-".contains(c))
            || !names.insert(name)
        {
            return Err("invalid or duplicate partition name".into());
        }
        let mut sites = vec![];
        let number = |x: &str| {
            x.trim()
                .parse::<usize>()
                .map_err(|_| format!("bad range in {name}"))
        };
        for r in ranges.split(',') {
            let (r, step) = r.split_once('\\').unwrap_or((r, "1"));
            let (lo, hi) = r.split_once('-').unwrap_or((r, r));
            let (lo, hi, step) = (number(lo)?, number(hi)?, number(step)?);
            if lo == 0 || hi < lo || hi > n || step == 0 {
                return Err(format!("range out of bounds in {name}"));
            }
            for i in (lo - 1..hi).step_by(step) {
                if covered[i] {
                    return Err(format!("overlapping site {}", i + 1));
                }
                covered[i] = true;
                sites.push(i);
            }
        }
        parts.push(Part {
            name: name.into(),
            model,
            sites,
        });
    }
    if covered.contains(&false) {
        return Err("partitions must cover all sites".into());
    }
    let mut fixed = parts.iter().filter(|p| !automatic(&p.model));
    if let Some(first) = fixed.next() {
        if fixed.any(|p| protein(&p.model) != protein(&first.model)) {
            return Err("mixed alphabets are unsupported".into());
        }
    }
    Ok(parts)
}

/// Classical cyclic Jacobi symmetric eigensolver: guaranteed machine-precision
/// orthogonality even for extreme profile mixtures (e.g., C10/C20) where QR
/// deflation in `nalgebra::SymmetricEigen` can lose accuracy.
pub(crate) fn jacobi_eigen(mut a: Mat<f64>) -> (Mat<f64>, VecD) {
    let n = a.nrows();
    let mut v = Mat::identity(n, n);
    let diag_scale = a
        .diagonal()
        .iter()
        .fold(1.0_f64, |acc, &x| acc.max(x.abs()));
    let tol = 1e-15 * diag_scale;
    for _ in 0..100 {
        let mut max_off = 0.0_f64;
        for p in 0..n {
            for q in (p + 1)..n {
                max_off = max_off.max(a[(p, q)].abs());
            }
        }
        if max_off <= tol {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[(p, q)];
                if apq.abs() <= tol * 1e-2 {
                    continue;
                }
                let app = a[(p, p)];
                let aqq = a[(q, q)];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + tau.hypot(1.0))
                } else {
                    -1.0 / (-tau + tau.hypot(1.0))
                };
                let c = 1.0 / t.hypot(1.0);
                let s = t * c;
                a[(p, p)] = app - t * apq;
                a[(q, q)] = aqq + t * apq;
                a[(p, q)] = 0.0;
                a[(q, p)] = 0.0;
                for r in 0..n {
                    if r != p && r != q {
                        let arp = a[(r, p)];
                        let arq = a[(r, q)];
                        let nrp = c * arp - s * arq;
                        let nrq = s * arp + c * arq;
                        a[(r, p)] = nrp;
                        a[(p, r)] = nrp;
                        a[(r, q)] = nrq;
                        a[(q, r)] = nrq;
                    }
                    let vrp = v[(r, p)];
                    let vrq = v[(r, q)];
                    v[(r, p)] = c * vrp - s * vrq;
                    v[(r, q)] = s * vrp + c * vrq;
                }
            }
        }
    }
    let vals = VecD::from_fn(n, |i, _| a[(i, i)]);
    (v, vals)
}

#[derive(Clone)]
struct Kernel {
    root: VecD,
    basis: Mat<f64>,
    lambda: VecD,
    left_ev_20: Option<[f64; 400]>,
    right_ev_20: Option<[f64; 400]>,
    left_ev_4: Option<[f64; 16]>,
    right_ev_4: Option<[f64; 16]>,
}
impl Kernel {
    fn new(pi: &[f64], rates: &[f64]) -> Self {
        let n = pi.len();
        let mut root = VecD::from_column_slice(pi);
        root /= root.sum();
        let mut sym = Mat::zeros(n, n);
        let mut k = 0;
        for i in 1..n {
            for j in 0..i {
                let r = rates[k];
                k += 1;
                sym[(i, j)] = r * (root[i] * root[j]).sqrt();
                sym[(j, i)] = sym[(i, j)];
                sym[(i, i)] -= r * root[j];
                sym[(j, j)] -= r * root[i];
            }
        }
        let scale = -root.dot(&sym.diagonal());
        let (eigenvectors, eigenvalues) = jacobi_eigen(sym / scale);
        let root = root.map(f64::sqrt);
        let (left_ev_20, right_ev_20) = if n == 20 {
            let mut left = [0.0; 400];
            let mut right = [0.0; 400];
            for k in 0..20 {
                for i in 0..20 {
                    left[k * 20 + i] = eigenvectors[(i, k)] / root[i];
                }
            }
            for j in 0..20 {
                let rj = root[j];
                for k in 0..20 {
                    right[j * 20 + k] = eigenvectors[(j, k)] * rj;
                }
            }
            (Some(left), Some(right))
        } else {
            (None, None)
        };
        let (left_ev_4, right_ev_4) = if n == 4 {
            let mut left = [0.0; 16];
            let mut right = [0.0; 16];
            for k in 0..4 {
                for i in 0..4 {
                    left[k * 4 + i] = eigenvectors[(i, k)] / root[i];
                }
            }
            for j in 0..4 {
                let rj = root[j];
                for k in 0..4 {
                    right[j * 4 + k] = eigenvectors[(j, k)] * rj;
                }
            }
            (Some(left), Some(right))
        } else {
            (None, None)
        };
        Self {
            root,
            basis: eigenvectors,
            lambda: eigenvalues,
            left_ev_20,
            right_ev_20,
            left_ev_4,
            right_ev_4,
        }
    }
    fn projection_4(&self, t: f64) -> [f64; 16] {
        let left = self.left_ev_4.as_ref().unwrap();
        let right = self.right_ev_4.as_ref().unwrap();
        let exp_l: [f64; 4] = std::array::from_fn(|k| (self.lambda[k] * t).exp());
        let mut out = [0.0; 16];
        for j in 0..4 {
            let rj = &right[j * 4..j * 4 + 4];
            let s0 = rj[0] * exp_l[0];
            let s1 = rj[1] * exp_l[1];
            let s2 = rj[2] * exp_l[2];
            let s3 = rj[3] * exp_l[3];
            for i in 0..4 {
                out[j * 4 + i] =
                    (left[i] * s0 + left[4 + i] * s1 + left[8 + i] * s2 + left[12 + i] * s3)
                        .max(0.0);
            }
        }
        out
    }
    fn projection_20(&self, t: f64) -> [f64; 400] {
        let left = self.left_ev_20.as_ref().unwrap();
        let right = self.right_ev_20.as_ref().unwrap();
        let exp_l: [f64; 20] = std::array::from_fn(|k| (self.lambda[k] * t).exp());
        let mut scaled = [0.0; 400];
        for j in 0..20 {
            let src = &right[j * 20..j * 20 + 20];
            let dst = &mut scaled[j * 20..j * 20 + 20];
            for k in 0..20 {
                dst[k] = src[k] * exp_l[k];
            }
        }
        let mut out = [0.0; 400];
        crate::simd::mat_mul_20(left, &scaled, &mut out);
        for v in &mut out {
            *v = v.max(0.);
        }
        out
    }
    fn projection(&self, t: f64) -> Mat<f64> {
        if !cfg!(feature = "reference") && self.left_ev_20.is_some() {
            return Mat::from_column_slice(20, 20, &self.projection_20(t));
        }
        let mut left = self.basis.clone();
        for j in 0..left.ncols() {
            left.column_mut(j).scale_mut((self.lambda[j] * t).exp());
        }
        let mut p = left * self.basis.transpose();
        for j in 0..p.ncols() {
            for i in 0..p.nrows() {
                p[(i, j)] = (p[(i, j)] * self.root[j] / self.root[i]).max(0.);
            }
        }
        p
    }
}
#[derive(Clone)]
struct Block {
    concurrent_starts: usize,
    data: Patterns,
    tips: Vec<u32>,
    kernels: Vec<(Kernel, f64)>,
    mixture: Option<&'static str>,
    opt_weights: bool,
    opt_freqs: bool,
    pi: Vec<f64>,
    rates: Vec<f64>,
    groups: Vec<Vec<usize>>,
    alpha: Option<f64>,
    freerate: Option<Vec<(f64, f64)>>,
    pinv: Option<f64>,
    part_rate: f64,
    invariant: Vec<f64>,
}
fn init_freerate(k: usize) -> Vec<(f64, f64)> {
    let raw: Vec<f64> = match k {
        2 => vec![0.2, 1.8],
        3 => vec![0.15, 0.85, 2.0],
        4 => crate::ml::gamma_means(1.0).to_vec(),
        _ => (0..k).map(|i| 0.2 + i as f64).collect(),
    };
    let w = 1.0 / k as f64;
    let mut cats: Vec<(f64, f64)> = raw.into_iter().map(|r| (r, w)).collect();
    normalize_freerate(&mut cats);
    cats
}
pub(crate) fn normalize_freerate(cats: &mut [(f64, f64)]) {
    for (r, w) in cats.iter_mut() {
        *r = r.clamp(1e-4, 100.0);
        *w = w.clamp(1e-4, 1.0);
    }
    let wsum: f64 = cats.iter().map(|&(_, w)| w).sum();
    for (_, w) in cats.iter_mut() {
        *w /= wsum;
    }
    let mean: f64 = cats.iter().map(|&(r, w)| r * w).sum();
    if mean > 0.0 {
        for (r, _) in cats.iter_mut() {
            *r /= mean;
        }
    }
}
impl Block {
    fn new(model: &str, data: Patterns) -> Self {
        let name = model.split('+').next().unwrap();
        if name == "LGWAG" {
            let mut lg = Self::new(&model.replacen(name, "LG", 1), data);
            let mut wag = Self::new(
                &model.replacen(name, "WAG", 1),
                Patterns {
                    n: lg.data.n,
                    columns: lg.data.columns.clone(),
                },
            );
            for (p, q) in lg.pi.iter_mut().zip(wag.pi) {
                *p = (*p + q) * 0.5;
            }
            for (p, q) in lg.invariant.iter_mut().zip(wag.invariant) {
                *p = (*p + q) * 0.5;
            }
            let k_lg = lg.kernels.remove(0).0;
            let k_wag = wag.kernels.remove(0).0;
            lg.kernels = vec![(k_lg, 0.5), (k_wag, 0.5)];
            lg.mixture = Some("LG:0.5,WAG:0.5");
            lg.opt_weights = model.contains("+W");
            lg.opt_freqs = false;
            return lg;
        }
        let (mut pi, rates) = if let Some((pi, r)) = matrices::load_table(name) {
            (pi, r)
        } else if name == "POISSON" {
            (vec![0.05; 20], vec![1.; 190])
        } else {
            (
                crate::ml::Model::new(model, &data).pi.as_slice().to_vec(),
                vec![1.; 6],
            )
        };
        // Lower triangle: 0=AC, 1=AG, 2=CG, 3=AT, 4=CT, 5=GT (= 1.0 reference).
        let groups = match name {
            "K80" | "HKY85" => vec![vec![1, 4]],
            "K81" | "K81UF" => vec![vec![1, 4], vec![2, 3]],
            "TN93" => vec![vec![1], vec![4]],
            "TIM2" => vec![vec![0, 3], vec![1], vec![4]],
            "TIM3" => vec![vec![0, 2], vec![1], vec![4]],
            "TVM" => vec![vec![0], vec![3], vec![2], vec![1, 4]],
            "SYM" | "GTR" => (0..5).map(|i| vec![i]).collect(),
            _ => vec![],
        };
        let profile_mix = if model.contains("+C60") {
            Some("C60")
        } else if model.contains("+C20") {
            Some("C20")
        } else if model.contains("+C10") {
            Some("C10")
        } else {
            None
        };
        let (kernels, mixture) = if let Some(mix_name) = profile_mix {
            let profiles = matrices::load_profiles(mix_name).expect("known profile mixture");
            pi.fill(0.0);
            let mut ks = Vec::with_capacity(profiles.len());
            for (w, prof) in profiles {
                for (dst, &src) in pi.iter_mut().zip(&prof) {
                    *dst += w * src;
                }
                ks.push((Kernel::new(&prof, &rates), w));
            }
            let sum: f64 = pi.iter().sum();
            for p in &mut pi {
                *p /= sum;
            }
            (ks, Some(mix_name))
        } else {
            if model.contains("+F") {
                pi.fill(0.);
                for (col, w) in &data.columns {
                    for &mask in col {
                        if mask.is_power_of_two() {
                            pi[mask.trailing_zeros() as usize] += *w as f64;
                        }
                    }
                }
                for p in &mut pi {
                    *p = p.max(1e-6);
                }
            }
            let sum: f64 = pi.iter().sum();
            for p in &mut pi {
                *p /= sum;
            }
            (vec![(Kernel::new(&pi, &rates), 1.0)], None)
        };
        let invariant = data
            .columns
            .iter()
            .map(|(col, _)| {
                let shared = col.iter().fold(u32::MAX, |m, b| m & b);
                pi.iter()
                    .enumerate()
                    .filter(|(i, _)| shared & (1 << i) != 0)
                    .map(|(_, x)| *x)
                    .sum()
            })
            .collect();
        let m = data.columns.len();
        let mut tips = vec![0u32; data.n * m];
        for (j, (col, _)) in data.columns.iter().enumerate() {
            for (v, &mask) in col.iter().enumerate() {
                tips[v * m + j] = mask;
            }
        }
        Self {
            concurrent_starts: 1,
            kernels,
            mixture,
            opt_weights: model.contains("+W"),
            opt_freqs: model.split('+').skip(1).any(|m| m == "FO"),
            data,
            tips,
            pi,
            rates,
            groups,
            invariant,
            alpha: model.contains("+G4").then_some(1.),
            freerate: freerate_count(model).map(init_freerate),
            pinv: model.contains("+I").then_some(0.1),
            part_rate: 1.0,
        }
    }
}

// Interleave four adjacent sites once per edge. Each optimization then
// reuses the same 20 contiguous vectors for all trial branch lengths.
fn pack_protein(coeff: &mut Mat<f64>) {
    if coeff.nrows() != 20 || cfg!(feature = "reference") {
        return;
    }
    for tile in coeff.as_mut_slice().as_chunks_mut::<80>().0 {
        let copy = *tile;
        for (i, dst) in tile.as_chunks_mut::<4>().0.iter_mut().enumerate() {
            dst.copy_from_slice(&[copy[i], copy[i + 20], copy[i + 40], copy[i + 60]]);
        }
    }
}

fn add_class(coeff: &Mat<f64>, exp: &VecD, weights: &[f64], probs: &mut [f64]) {
    if coeff.nrows() == 20 && crate::simd::enabled() {
        let start = crate::simd::add_class_tiles(coeff.as_slice(), exp.as_slice(), weights, probs);
        for j in start..coeff.ncols() {
            probs[j] += weights[j] * coeff.column(j).dot(exp).max(0.);
        }
        return;
    }
    class_dots(coeff, exp, |j, v| probs[j] += weights[j] * v.max(0.));
}

// Derivatives use the same packed layout but must retain their signs.
fn class_dots(coeff: &Mat<f64>, exp: &VecD, mut visit: impl FnMut(usize, f64)) {
    use wide::f64x4;
    let mut start = 0;
    if coeff.nrows() == 20 && !cfg!(feature = "reference") {
        let factors: [_; 20] = std::array::from_fn(|i| f64x4::splat(exp[i]));
        for tile in coeff.as_slice().as_chunks::<80>().0 {
            let product = |i: usize| {
                let lanes: [f64; 4] = tile[4 * i..4 * i + 4].try_into().unwrap();
                f64x4::from(lanes) * factors[i]
            };
            // Same eight partial sums and scalar tail as nalgebra's dot.
            let mut sum = f64x4::splat(0.);
            for i in 0..4 {
                sum += (product(i) + product(i + 8)) + (product(i + 4) + product(i + 12));
            }
            for i in 16..20 {
                sum += product(i);
            }
            for (j, v) in sum.to_array().into_iter().enumerate() {
                visit(start + j, v);
            }
            start += 4;
        }
    }
    for j in start..coeff.ncols() {
        visit(j, coeff.column(j).dot(exp));
    }
}

struct Component {
    kernel_idx: usize,
    coeff: Mat<f64>,
    rate: f64,
    scale: Vec<f64>,
}
struct Terms {
    classes: Vec<Component>,
    offset: f64,
    site_offsets: Vec<f64>,
    constant: Vec<f64>,
}
// A cache lives only for one immutable set of substitution parameters.
// Each class has its own entries indexed by internal node.
struct Partial {
    children: [(usize, f64); 2],
    value: Option<Scaled>,
    gap: usize,
}
struct Scaled {
    profile: Mat<f64>,
    logs: Vec<f64>,
}
type ClassCache = Vec<Option<Partial>>;
type BlockCache = Vec<ClassCache>;

// Every retained profile owns a disjoint downward path of stride
// internal nodes. The worst-case retained count is floor((n-2)/stride).
fn stride(b: &Block) -> usize {
    if b.data.n < 256 || b.pi.len() != 20 || b.categories() <= 1 {
        return 1;
    }
    let dense =
        (b.data.n - 2) as u128 * b.data.columns.len() as u128 * 21 * b.categories() as u128 * 8;
    if dense > 2 * 1024 * 1024 * 1024 {
        4
    } else {
        2
    }
}

fn cache_bytes(blocks: &[Block]) -> u128 {
    blocks
        .iter()
        .map(|b| {
            ((b.data.n - 2) / stride(b)) as u128
                * b.data.columns.len() as u128
                * (b.pi.len() + 1) as u128
                * b.categories() as u128
                * 8
        })
        .sum::<u128>()
}
// Split one ranking budget across concurrent starts. A partial final batch
// gets back the unused slots. Do not block a Rayon worker on another start.
fn ranking_workers(blocks: &[Block], limit: usize) -> usize {
    let active = blocks[0].concurrent_starts;
    (rayon::current_num_threads().min(limit) / active).max(1)
}

fn cache_budget_mib(workers: usize) -> u32 {
    std::env::var("PHYRUST_CACHE_MIB")
        .ok()
        .and_then(|v| v.parse::<u32>().ok())
        .unwrap_or(if workers == 1 { 1024 } else { 256 })
}

fn cache(blocks: &[Block], workers: usize) -> Vec<BlockCache> {
    let bytes = cache_bytes(blocks);
    // Budget for retained numeric arrays, excluding transient workspaces.
    let budget = cache_budget_mib(workers);
    let available = budget as u128 * 1024 * 1024 / blocks[0].concurrent_starts as u128;
    let enabled = bytes * workers as u128 <= available;
    blocks
        .iter()
        .map(|b| {
            if !enabled {
                return Vec::new();
            }
            (0..b.categories())
                .map(|_| (0..b.data.n - 2).map(|_| None).collect())
                .collect()
        })
        .collect()
}

// Keep edge order stable while avoiding a scan of all edges for every
// internal node and rate class. Unrooted binary nodes have degree three.
fn adjacency(t: &Tree) -> Vec<[(usize, usize); 3]> {
    let mut links = vec![[(usize::MAX, 0); 3]; t.n - 2];
    for (i, e) in t.edges.iter().enumerate() {
        let [a, b] = e.ends;
        for (u, v) in [(a, b), (b, a)] {
            if u >= t.n {
                *links[u - t.n]
                    .iter_mut()
                    .find(|x| x.0 == usize::MAX)
                    .unwrap() = (v, i);
            }
        }
    }
    links
}

thread_local! {
    static MAT_SCRATCH: std::cell::RefCell<Vec<f64>> = const { std::cell::RefCell::new(Vec::new()) };
    static EVAL_SCRATCH: std::cell::RefCell<(Vec<f64>, Vec<f64>, Vec<f64>)> =
        const { std::cell::RefCell::new((Vec::new(), Vec::new(), Vec::new())) };
}

fn fill_tip_20(p: &[f64; 400], tip_row: &[u32], dst: &mut [f64]) {
    let columns = p.as_chunks::<20>().0;
    let mut missing = None;
    for (out_col, &raw_mask) in dst.as_chunks_mut::<20>().0.iter_mut().zip(tip_row) {
        let mut mask = raw_mask;
        if mask.is_power_of_two() {
            *out_col = columns[mask.trailing_zeros() as usize];
        } else if mask == (1 << 20) - 1 {
            *out_col = *missing.get_or_insert_with(|| {
                let mut sum = [0.; 20];
                for col in columns {
                    for i in 0..20 {
                        sum[i] += col[i];
                    }
                }
                sum
            });
        } else {
            out_col.fill(0.);
            while mask != 0 {
                let src = &columns[mask.trailing_zeros() as usize];
                for i in 0..20 {
                    out_col[i] += src[i];
                }
                mask &= mask - 1;
            }
        }
    }
}

fn mul_tip_20(p: &[f64; 400], tip_row: &[u32], dst: &mut [f64]) {
    let columns = p.as_chunks::<20>().0;
    let mut missing = None;
    for (out_col, &raw_mask) in dst.as_chunks_mut::<20>().0.iter_mut().zip(tip_row) {
        let mut mask = raw_mask;
        if mask.is_power_of_two() {
            let src = &columns[mask.trailing_zeros() as usize];
            for i in 0..20 {
                out_col[i] *= src[i];
            }
        } else if mask == (1 << 20) - 1 {
            let src = missing.get_or_insert_with(|| {
                let mut sum = [0.; 20];
                for col in columns {
                    for i in 0..20 {
                        sum[i] += col[i];
                    }
                }
                sum
            });
            for i in 0..20 {
                out_col[i] *= src[i];
            }
        } else {
            let mut sum = [0.; 20];
            while mask != 0 {
                let src = &columns[mask.trailing_zeros() as usize];
                for i in 0..20 {
                    sum[i] += src[i];
                }
                mask &= mask - 1;
            }
            for i in 0..20 {
                out_col[i] *= sum[i];
            }
        }
    }
}

struct Pruning<'a> {
    block: &'a Block,
    kernel: &'a Kernel,
    tree: &'a Tree,
    links: &'a [[(usize, usize); 3]],
    rate: f64,
    scale: &'a mut [f64],
}
impl Pruning<'_> {
    fn children(&self, u: usize, parent: usize) -> [(usize, f64); 2] {
        let mut children = self.links[u - self.tree.n]
            .into_iter()
            .filter(|&(v, _)| v != parent)
            .map(|(v, e)| (v, self.tree.edges[e].length));
        [children.next().unwrap(), children.next().unwrap()]
    }
    fn project(&self, v: usize, length: f64, child: Option<&Mat<f64>>) -> Mat<f64> {
        let m = self.block.data.columns.len();
        if self.kernel.left_ev_20.is_some() && !cfg!(feature = "reference") {
            let p = self.kernel.projection_20(length * self.rate);
            let mut out = Mat::zeros(20, m);
            if let Some(x) = child {
                crate::simd::mat_mul_20(&p, x.as_slice(), out.as_mut_slice());
            } else {
                fill_tip_20(&p, &self.block.tips[v * m..(v + 1) * m], out.as_mut_slice());
            }
            return out;
        }
        if self.kernel.left_ev_4.is_some() && !cfg!(feature = "reference") {
            let p = self.kernel.projection_4(length * self.rate);
            let mut out = Mat::zeros(4, m);
            let out_cols = out.as_mut_slice().as_chunks_mut::<4>().0;
            if let Some(x) = child {
                let x_cols = x.as_slice().as_chunks::<4>().0;
                crate::simd::dna_mat_mul_4(&p, x_cols, out_cols);
            } else {
                let lut: [[f64; 4]; 16] = std::array::from_fn(|mask| {
                    let mut v = [0.0; 4];
                    for k in 0..4 {
                        if mask & (1 << k) != 0 {
                            for i in 0..4 {
                                v[i] += p[k * 4 + i];
                            }
                        }
                    }
                    v
                });
                let tip_row = &self.block.tips[v * m..(v + 1) * m];
                for (dst, &mask) in out_cols.iter_mut().zip(tip_row) {
                    *dst = lut[(mask & 15) as usize];
                }
            }
            return out;
        }
        let p = self.kernel.projection(length * self.rate);
        if let Some(x) = child {
            return p * x;
        }
        // A tip is a mask. Multiplying by its indicator vector just sums
        // the corresponding columns, including all states for missing data.
        let mut out = Mat::zeros(p.nrows(), m);
        for (mut dst, (states, _)) in out.column_iter_mut().zip(&self.block.data.columns) {
            let mut mask = states[v];
            while mask != 0 {
                let src = p.column(mask.trailing_zeros() as usize);
                dst += src;
                mask &= mask - 1;
            }
        }
        out
    }
    fn normalize(x: &mut Mat<f64>, logs: &mut [f64]) {
        if x.nrows() == 20 && !cfg!(feature = "reference") {
            for (col, s) in x
                .as_mut_slice()
                .as_chunks_mut::<20>()
                .0
                .iter_mut()
                .zip(logs)
            {
                let mut maxima = [0.0_f64; 4];
                for chunk in col.as_chunks::<4>().0 {
                    for i in 0..4 {
                        maxima[i] = maxima[i].max(chunk[i]);
                    }
                }
                let v = maxima[0].max(maxima[1]).max(maxima[2].max(maxima[3]));
                if v > 0. {
                    for x in col {
                        *x /= v;
                    }
                    *s += v.ln();
                }
            }
            return;
        }
        for (mut col, s) in x.column_iter_mut().zip(logs) {
            let v = col.max();
            if v > 0. {
                col /= v;
                *s += v.ln();
            }
        }
    }
    fn normalize_lazy(x: &mut Mat<f64>, logs: &mut [f64]) {
        if x.nrows() == 20 {
            for (col, s) in x
                .as_mut_slice()
                .as_chunks_mut::<20>()
                .0
                .iter_mut()
                .zip(logs)
            {
                let mut maxima = [0.0_f64; 4];
                for chunk in col.as_chunks::<4>().0 {
                    for i in 0..4 {
                        maxima[i] = maxima[i].max(chunk[i]);
                    }
                }
                let mut v = maxima[0].max(maxima[1]).max(maxima[2].max(maxima[3]));
                if v > 0.0 && v < crate::simd::SCALE_THRESHOLD {
                    while v < crate::simd::SCALE_THRESHOLD {
                        for val in col.iter_mut() {
                            *val *= crate::simd::SCALE_UP;
                        }
                        v *= crate::simd::SCALE_UP;
                        *s -= crate::simd::LOG_SCALE_UP;
                    }
                }
            }
            return;
        }
        if x.nrows() == 4 {
            for (col, s) in x.as_mut_slice().as_chunks_mut::<4>().0.iter_mut().zip(logs) {
                let mut v = col[0].max(col[1]).max(col[2].max(col[3]));
                if v > 0.0 && v < crate::simd::SCALE_THRESHOLD {
                    while v < crate::simd::SCALE_THRESHOLD {
                        for val in col.iter_mut() {
                            *val *= crate::simd::SCALE_UP;
                        }
                        v *= crate::simd::SCALE_UP;
                        *s -= crate::simd::LOG_SCALE_UP;
                    }
                }
            }
            return;
        }
        Self::normalize(x, logs);
    }
    fn plain(&mut self, u: usize, parent: usize) -> Mat<f64> {
        let m = self.block.data.columns.len();
        if u < self.tree.n {
            return Mat::from_fn(self.block.pi.len(), m, |i, j| {
                f64::from(self.block.data.columns[j].0[u] & (1 << i) != 0)
            });
        }
        if self.kernel.left_ev_20.is_some() && !cfg!(feature = "reference") {
            let [(v0, l0), (v1, l1)] = self.children(u, parent);
            let c0 = (v0 >= self.tree.n).then(|| self.plain(v0, u));
            let c1 = (v1 >= self.tree.n).then(|| self.plain(v1, u));
            let mut x = self.project(v0, l0, c0.as_ref());
            let p1 = self.kernel.projection_20(l1 * self.rate);
            if let Some(ref child1) = c1 {
                MAT_SCRATCH.with(|cell| {
                    let mut buf = cell.borrow_mut();
                    buf.resize(20 * m, 0.);
                    crate::simd::mat_mul_20(&p1, child1.as_slice(), &mut buf[..20 * m]);
                    for (dst, &src) in x.as_mut_slice().iter_mut().zip(&buf[..20 * m]) {
                        *dst *= src;
                    }
                });
            } else {
                mul_tip_20(
                    &p1,
                    &self.block.tips[v1 * m..(v1 + 1) * m],
                    x.as_mut_slice(),
                );
            }
            Self::normalize_lazy(&mut x, self.scale);
            return x;
        }
        let mut x = Mat::from_element(self.block.pi.len(), m, 1.);
        for (v, length) in self.children(u, parent) {
            let child = (v >= self.tree.n).then(|| self.plain(v, u));
            x.component_mul_assign(&self.project(v, length, child.as_ref()));
        }
        if cfg!(feature = "reference") {
            Self::normalize(&mut x, self.scale);
        } else {
            Self::normalize_lazy(&mut x, self.scale);
        }
        x
    }
    // A missing value is a checkpoint gap, never a missing dependency:
    // descend at most stride-1 levels to stored values or tips.
    fn combine(&self, children: [(usize, f64); 2], entries: &ClassCache) -> Scaled {
        let n = self.tree.n;
        let m = self.block.data.columns.len();
        let mut logs = vec![0.; m];
        if self.kernel.left_ev_20.is_some() && !cfg!(feature = "reference") {
            let [(v0, l0), (v1, l1)] = children;
            let mut profile = if v0 < n {
                self.project(v0, l0, None)
            } else {
                let entry = entries[v0 - n].as_ref().unwrap();
                let temporary;
                let child = match &entry.value {
                    Some(x) => x,
                    None => {
                        temporary = self.combine(entry.children, entries);
                        &temporary
                    }
                };
                if n >= 256 {
                    for (s, l) in logs.iter_mut().zip(&child.logs) {
                        *s += l;
                    }
                }
                self.project(v0, l0, Some(&child.profile))
            };
            let p1 = self.kernel.projection_20(l1 * self.rate);
            if v1 < n {
                mul_tip_20(
                    &p1,
                    &self.block.tips[v1 * m..(v1 + 1) * m],
                    profile.as_mut_slice(),
                );
            } else {
                let entry = entries[v1 - n].as_ref().unwrap();
                let temporary;
                let child = match &entry.value {
                    Some(x) => x,
                    None => {
                        temporary = self.combine(entry.children, entries);
                        &temporary
                    }
                };
                if n >= 256 {
                    for (s, l) in logs.iter_mut().zip(&child.logs) {
                        *s += l;
                    }
                }
                MAT_SCRATCH.with(|cell| {
                    let mut buf = cell.borrow_mut();
                    buf.resize(20 * m, 0.);
                    crate::simd::mat_mul_20(&p1, child.profile.as_slice(), &mut buf[..20 * m]);
                    for (dst, &src) in profile.as_mut_slice().iter_mut().zip(&buf[..20 * m]) {
                        *dst *= src;
                    }
                });
            }
            Self::normalize_lazy(&mut profile, &mut logs);
            return Scaled { profile, logs };
        }
        let [mut profile, right] = children.map(|(v, length)| {
            if v < n {
                return self.project(v, length, None);
            }
            let entry = entries[v - n].as_ref().unwrap();
            let temporary;
            let child = match &entry.value {
                Some(x) => x,
                None => {
                    temporary = self.combine(entry.children, entries);
                    &temporary
                }
            };
            if n >= 256 {
                for (s, l) in logs.iter_mut().zip(&child.logs) {
                    *s += l;
                }
            }
            self.project(v, length, Some(&child.profile))
        });
        profile.component_mul_assign(&right);
        if cfg!(feature = "reference") {
            Self::normalize(&mut profile, &mut logs);
        } else {
            Self::normalize_lazy(&mut profile, &mut logs);
        }
        Scaled { profile, logs }
    }

    fn rebuild(&self, u: usize, children: [(usize, f64); 2], entries: &mut ClassCache) {
        let n = self.tree.n;
        // Keep the orientation/length key even when dropping the large
        // arrays. Any change below a gap still propagates to its parent.
        let depth = 1 + children
            .iter()
            .map(|&(v, _)| {
                if v < n {
                    0
                } else {
                    entries[v - n].as_ref().unwrap().gap
                }
            })
            .max()
            .unwrap();
        let gap = if depth >= stride(self.block) {
            0
        } else {
            depth
        };
        let value = (gap == 0).then(|| self.combine(children, entries));
        entries[u - n] = Some(Partial {
            children,
            value,
            gap,
        });
    }

    // All four categories see the same tree and have identical dependency
    // keys. Determine dirty nodes once, children before parents. No hashes.
    fn plan(
        &self,
        u: usize,
        parent: usize,
        entries: &ClassCache,
        changes: &mut Vec<(usize, [(usize, f64); 2])>,
    ) -> bool {
        let n = self.tree.n;
        if u < n {
            return false;
        }
        let children = self.children(u, parent);
        let mut dirty = entries[u - n]
            .as_ref()
            .is_none_or(|x| x.children != children);
        for (v, _) in children {
            dirty |= self.plan(v, u, entries, changes);
        }
        if dirty {
            changes.push((u, children));
        }
        dirty
    }

    // A changed descendant invalidates every ancestor. Large trees store
    // cumulative subtree scales instead of adding all site logs on each hit.
    fn refresh(&mut self, u: usize, parent: usize, entries: &mut ClassCache) -> bool {
        let n = self.tree.n;
        if u < n {
            return false;
        }
        let children = self.children(u, parent);
        let mut dirty = entries[u - n]
            .as_ref()
            .is_none_or(|x| x.children != children);
        for (v, _) in children {
            dirty |= self.refresh(v, u, entries);
        }
        if dirty {
            self.rebuild(u, children, entries);
        }
        if n >= 256 {
            return dirty;
        }
        for (s, l) in self.scale.iter_mut().zip(
            &entries[u - n]
                .as_ref()
                .unwrap()
                .value
                .as_ref()
                .unwrap()
                .logs,
        ) {
            *s += l;
        }
        dirty
    }
}
impl Block {
    fn primary_kernel(&self) -> &Kernel {
        &self.kernels[0].0
    }
    fn categories(&self) -> usize {
        let base = if let Some(fr) = &self.freerate {
            fr.len()
        } else if self.alpha.is_some() {
            4
        } else {
            1
        };
        base * self.kernels.len()
    }
    /// Variable rate classes as `(kernel_idx, effective_rate, weight)`.
    fn rate_classes(&self) -> Vec<(usize, f64, f64)> {
        let pinv = self.pinv.unwrap_or(0.);
        let var = 1. - pinv;
        let base: Vec<(f64, f64)> = if let Some(fr) = &self.freerate {
            fr.iter().map(|&(r, w)| (r / var, w * var)).collect()
        } else if let Some(a) = self.alpha {
            let means = crate::ml::gamma_means(a);
            let w = var / 4.;
            means.into_iter().map(|r| (r / var, w)).collect()
        } else {
            vec![(1. / var, var)]
        };
        let mut out = Vec::with_capacity(base.len() * self.kernels.len());
        for (k_idx, &(_, kw)) in self.kernels.iter().enumerate() {
            for &(r, rw) in &base {
                out.push((k_idx, r, rw * kw));
            }
        }
        out
    }
    fn matrix(&self, idx: usize) -> &Kernel {
        &self.kernels[idx].0
    }
    fn terms(&self, t: &Tree, e: usize, cache: &mut [ClassCache]) -> Terms {
        let links = adjacency(t);
        self.terms_with_links(t, &links, e, cache)
    }
    fn terms_with_links(
        &self,
        t: &Tree,
        links: &[[(usize, usize); 3]],
        e: usize,
        cache: &mut [ClassCache],
    ) -> Terms {
        let [a, b] = t.edges[e].ends;
        let rate_spec = self.rate_classes();
        let pinv = self.pinv.unwrap_or(0.);
        let mut constant: Vec<_> = self.invariant.iter().map(|p| (pinv * p).ln()).collect();
        let mut scratch;
        let slots = if cache.is_empty() {
            scratch = (0..rate_spec.len())
                .map(|_| ClassCache::new())
                .collect::<Vec<_>>();
            &mut scratch[..]
        } else {
            cache
        };
        let shared =
            t.n >= 256 && slots.len() > 1 && !slots[0].is_empty() && !cfg!(feature = "reference");
        let mut changes = Vec::new();
        if shared {
            let planner = Pruning {
                block: self,
                kernel: self.primary_kernel(),
                tree: t,
                links,
                rate: 1.,
                scale: &mut [],
            };
            planner.plan(a, b, &slots[0], &mut changes);
            planner.plan(b, a, &slots[0], &mut changes);
        }
        let part_rate = self.part_rate;
        let compute = |((kernel_idx, r, w), entries): ((usize, f64, f64), &mut ClassCache)| {
            let kernel = self.matrix(kernel_idx);
            let rate = r * part_rate;
            let mut scale = vec![w.ln(); constant.len()];
            if shared {
                let pruning = Pruning {
                    block: self,
                    kernel,
                    tree: t,
                    links,
                    rate,
                    scale: &mut scale,
                };
                for &(u, children) in &changes {
                    pruning.rebuild(u, children, entries);
                }
            }
            let mut coeff = if let (Some(right_ev), false) =
                (&kernel.right_ev_20, cfg!(feature = "reference"))
            {
                let m = constant.len();
                let mut side_into = |u, v, dst: &mut [f64]| {
                    let mut pruning = Pruning {
                        block: self,
                        kernel,
                        tree: t,
                        links,
                        rate,
                        scale: &mut scale,
                    };
                    if u >= t.n && !entries.is_empty() {
                        if !shared {
                            pruning.refresh(u, v, entries);
                        }
                        let entry = entries[u - t.n].as_ref().unwrap();
                        let temporary;
                        let value = match &entry.value {
                            Some(x) => x,
                            None => {
                                temporary = pruning.combine(entry.children, entries);
                                &temporary
                            }
                        };
                        if t.n >= 256 {
                            for (s, l) in scale.iter_mut().zip(&value.logs) {
                                *s += l;
                            }
                        }
                        crate::simd::mat_mul_20(right_ev, value.profile.as_slice(), dst);
                    } else {
                        let plain = pruning.plain(u, v);
                        crate::simd::mat_mul_20(right_ev, plain.as_slice(), dst);
                    }
                };
                let mut out = Mat::zeros(20, m);
                side_into(a, b, out.as_mut_slice());
                let mut second_plain = None;
                if !(b >= t.n && !entries.is_empty()) {
                    let mut pruning = Pruning {
                        block: self,
                        kernel,
                        tree: t,
                        links,
                        rate,
                        scale: &mut scale,
                    };
                    second_plain = Some(pruning.plain(b, a));
                } else {
                    let mut pruning = Pruning {
                        block: self,
                        kernel,
                        tree: t,
                        links,
                        rate,
                        scale: &mut scale,
                    };
                    if !shared {
                        pruning.refresh(b, a, entries);
                    }
                }
                let entry_temp;
                let b_slice: &[f64] = if let Some(ref plain) = second_plain {
                    plain.as_slice()
                } else {
                    let entry = entries[b - t.n].as_ref().unwrap();
                    let pruning = Pruning {
                        block: self,
                        kernel,
                        tree: t,
                        links,
                        rate,
                        scale: &mut scale,
                    };
                    let value = match &entry.value {
                        Some(x) => x,
                        None => {
                            entry_temp = pruning.combine(entry.children, entries);
                            &entry_temp
                        }
                    };
                    if t.n >= 256 {
                        for (s, l) in scale.iter_mut().zip(&value.logs) {
                            *s += l;
                        }
                    }
                    value.profile.as_slice()
                };
                MAT_SCRATCH.with(|cell| {
                    let mut buf = cell.borrow_mut();
                    buf.resize(20 * m, 0.);
                    crate::simd::mat_mul_20(right_ev, b_slice, &mut buf[..20 * m]);
                    for (dst, &src) in out.as_mut_slice().iter_mut().zip(&buf[..20 * m]) {
                        *dst *= src;
                    }
                });
                out
            } else {
                let mut side = |u, v| {
                    let mut pruning = Pruning {
                        block: self,
                        kernel,
                        tree: t,
                        links,
                        rate,
                        scale: &mut scale,
                    };
                    let mut x = if u >= t.n && !entries.is_empty() {
                        if !shared {
                            pruning.refresh(u, v, entries);
                        }
                        {
                            let entry = entries[u - t.n].as_ref().unwrap();
                            let temporary;
                            let value = match &entry.value {
                                Some(x) => x,
                                None => {
                                    temporary = pruning.combine(entry.children, entries);
                                    &temporary
                                }
                            };
                            if t.n >= 256 {
                                for (s, l) in scale.iter_mut().zip(&value.logs) {
                                    *s += l;
                                }
                            }
                            value.profile.clone()
                        }
                    } else {
                        pruning.plain(u, v)
                    };
                    for mut col in x.column_iter_mut() {
                        col.component_mul_assign(&kernel.root);
                    }
                    kernel.basis.transpose() * x
                };
                side(a, b).component_mul(&side(b, a))
            };
            pack_protein(&mut coeff);
            Component {
                kernel_idx,
                coeff,
                rate,
                scale,
            }
        };
        // One independent cache per category. Indexed collection preserves
        // the order of the later floating-point reduction.
        let mut classes: Vec<_> = if rate_spec.len() > 1
            && (constant.len() >= 256
                || (t.n >= 256 && constant.len() >= 96)
                || (self.kernels.len() >= 10 && constant.len() >= 16))
            && self.primary_kernel().root.len() == 20
            && rayon::current_num_threads() > 1
        {
            rate_spec
                .into_par_iter()
                .zip(slots.par_iter_mut())
                .map(compute)
                .collect()
        } else {
            rate_spec
                .into_iter()
                .zip(slots.iter_mut())
                .map(compute)
                .collect()
        };
        // Scale each site separately before combining rate categories.
        let mut offset = 0.;
        let mut site_offsets = Vec::with_capacity(constant.len());
        for (j, (value, (_, w))) in constant.iter_mut().zip(&self.data.columns).enumerate() {
            let mx = classes.iter().fold(*value, |x, c| x.max(c.scale[j]));
            *value = (*value - mx).exp();
            for c in &mut classes {
                c.scale[j] = (c.scale[j] - mx).exp();
            }
            site_offsets.push(mx);
            offset += mx * (*w as f64);
        }
        Terms {
            classes,
            offset,
            site_offsets,
            constant,
        }
    }
    fn site_log_likes(&self, terms: &Terms, x: f64) -> Vec<f64> {
        let mut probs = terms.constant.clone();
        for c in &terms.classes {
            let exp = self
                .matrix(c.kernel_idx)
                .lambda
                .map(|v| (v * x * c.rate).exp());
            add_class(&c.coeff, &exp, &c.scale, &mut probs);
        }
        probs
            .into_iter()
            .zip(&terms.site_offsets)
            .map(|(p, &mx)| p.ln() + mx)
            .collect()
    }
    fn eval(&self, terms: &Terms, x: f64) -> f64 {
        EVAL_SCRATCH.with(|cell| {
            let mut scratch = cell.borrow_mut();
            let probs = &mut scratch.0;
            probs.clear();
            probs.extend_from_slice(&terms.constant);
            for c in &terms.classes {
                let exp = self
                    .matrix(c.kernel_idx)
                    .lambda
                    .map(|v| (v * x * c.rate).exp());
                add_class(&c.coeff, &exp, &c.scale, probs);
            }
            terms.offset
                + probs
                    .iter()
                    .zip(&self.data.columns)
                    .map(|(p, (_, w))| p.ln() * (*w as f64))
                    .sum::<f64>()
        })
    }
    // Scale factors do not depend on the focal edge. The invariant
    // mass enters the denominator once and has zero derivatives.
    fn derivatives(&self, terms: &Terms, x: f64) -> Option<[f64; 3]> {
        EVAL_SCRATCH.with(|cell| {
            let mut scratch = cell.borrow_mut();
            let (p, d, h) = &mut *scratch;
            let len = terms.constant.len();
            p.clear();
            p.extend_from_slice(&terms.constant);
            d.resize(len, 0.);
            d[..len].fill(0.);
            h.resize(len, 0.);
            h[..len].fill(0.);
            for c in &terms.classes {
                let lambda = &self.matrix(c.kernel_idx).lambda;
                if c.coeff.nrows() == 20 && crate::simd::enabled() {
                    let f0: [f64; 20] = std::array::from_fn(|i| (lambda[i] * x * c.rate).exp());
                    let f1: [f64; 20] = std::array::from_fn(|i| f0[i] * lambda[i] * c.rate);
                    let f2: [f64; 20] = std::array::from_fn(|i| f1[i] * lambda[i] * c.rate);
                    let start = crate::simd::derivatives_fused_tiles(
                        c.coeff.as_slice(),
                        &f0,
                        &f1,
                        &f2,
                        &c.scale,
                        &mut p[..len],
                        &mut d[..len],
                        &mut h[..len],
                    )?;
                    for j in start..len {
                        let col = c.coeff.column(j);
                        let mut vp = 0.;
                        let mut vd = 0.;
                        let mut vh = 0.;
                        for i in 0..20 {
                            let cv = col[i];
                            vp += cv * f0[i];
                            vd += cv * f1[i];
                            vh += cv * f2[i];
                        }
                        if !(vp > 0. && vp.is_finite()) {
                            return None;
                        }
                        let w = c.scale[j];
                        p[j] += w * vp;
                        d[j] += w * vd;
                        h[j] += w * vh;
                    }
                    continue;
                }
                if c.coeff.nrows() == 4 {
                    let f0: [f64; 4] = std::array::from_fn(|i| (lambda[i] * x * c.rate).exp());
                    let f1: [f64; 4] = std::array::from_fn(|i| f0[i] * lambda[i] * c.rate);
                    let f2: [f64; 4] = std::array::from_fn(|i| f1[i] * lambda[i] * c.rate);
                    let cols = c.coeff.as_slice().as_chunks::<4>().0;
                    if !crate::simd::dna_edge_derivs(
                        cols,
                        &f0,
                        &f1,
                        &f2,
                        &c.scale,
                        &mut p[..len],
                        &mut d[..len],
                        &mut h[..len],
                    ) {
                        return None;
                    }
                    continue;
                }
                let mut factor = lambda.map(|v| (v * x * c.rate).exp());
                let mut valid = true;
                class_dots(&c.coeff, &factor, |j, v| {
                    valid &= v > 0. && v.is_finite();
                    p[j] += c.scale[j] * v;
                });
                if !valid {
                    return None;
                }
                for dest in [&mut d[..len], &mut h[..len]] {
                    for (v, l) in factor.iter_mut().zip(lambda.iter()) {
                        *v *= l * c.rate;
                    }
                    class_dots(&c.coeff, &factor, |j, v| dest[j] += c.scale[j] * v);
                }
            }
            let mut out = [0.; 3];
            for (j, (_, w)) in self.data.columns.iter().enumerate() {
                let g = d[j] / p[j];
                let weight = *w as f64;
                out[0] += weight * p[j].ln();
                out[1] += weight * g;
                out[2] += weight * (h[j] / p[j] - g * g);
            }
            out[0] += terms.offset;
            out.iter().all(|v| v.is_finite()).then_some(out)
        })
    }

    fn score(&self, t: &Tree) -> f64 {
        if cfg!(feature = "reference") || self.primary_kernel().left_ev_20.is_none() {
            return self.eval(&self.terms(t, 0, &mut []), t.edges[0].length);
        }
        let [a, b] = t.edges[0].ends;
        let length = t.edges[0].length;
        let links = adjacency(t);
        let rate_spec = self.rate_classes();
        let pinv = self.pinv.unwrap_or(0.);
        let part_rate = self.part_rate;
        let m = self.data.columns.len();
        let compute = |(kernel_idx, r, w): (usize, f64, f64)| {
            let kernel = self.matrix(kernel_idx);
            let rate = r * part_rate;
            let mut scale = vec![w.ln(); m];
            let mut pruning = Pruning {
                block: self,
                kernel,
                tree: t,
                links: &links,
                rate,
                scale: &mut scale,
            };
            let xa = pruning.plain(a, b);
            let xb_raw = (b >= t.n).then(|| pruning.plain(b, a));
            let xb = pruning.project(b, length, xb_raw.as_ref());
            let pi_k: [f64; 20] = std::array::from_fn(|i| kernel.root[i] * kernel.root[i]);
            let mut logs = Vec::with_capacity(m);
            let xa_cols = xa.as_slice().as_chunks::<20>().0;
            let xb_cols = xb.as_slice().as_chunks::<20>().0;
            for ((ca, cb), &s) in xa_cols.iter().zip(xb_cols).zip(&scale) {
                let mut sum = 0.;
                for i in 0..20 {
                    sum += pi_k[i] * ca[i] * cb[i];
                }
                logs.push(s + sum.max(0.).ln());
            }
            logs
        };
        let class_logs: Vec<Vec<f64>> = if rate_spec.len() > 1
            && (m >= 64 || t.n >= 64 || (self.kernels.len() >= 10 && m >= 16))
            && rayon::current_num_threads() > 1
        {
            rate_spec.into_par_iter().map(compute).collect()
        } else {
            rate_spec.into_iter().map(compute).collect()
        };
        let mut total = 0.;
        for (j, (_, w)) in self.data.columns.iter().enumerate() {
            let inv_log = if pinv > 0. && self.invariant[j] > 0. {
                (pinv * self.invariant[j]).ln()
            } else {
                f64::NEG_INFINITY
            };
            let mx = class_logs.iter().fold(inv_log, |acc, v| acc.max(v[j]));
            if !mx.is_finite() {
                return mx;
            }
            let mut sum = (inv_log - mx).exp();
            for v in &class_logs {
                sum += (v[j] - mx).exp();
            }
            total += (*w as f64) * (mx + sum.ln());
        }
        total
    }
    /// EM optimization of mixture component weights on a fixed tree:
    /// computes per-component site log-likelihoods once in parallel, then runs
    /// closed-form EM updates in memory until convergence.
    fn kernel_site_log_likelihoods(&self, t: &Tree) -> Vec<Vec<f64>> {
        let k_count = self.kernels.len();
        let [a, b] = t.edges[0].ends;
        let length = t.edges[0].length;
        let links = adjacency(t);
        let pinv = self.pinv.unwrap_or(0.0);
        let var = 1.0 - pinv;
        let base_rates: Vec<(f64, f64)> = if let Some(fr) = &self.freerate {
            fr.iter().map(|&(r, w)| (r / var, w * var)).collect()
        } else if let Some(al) = self.alpha {
            let means = crate::ml::gamma_means(al);
            let w = var / 4.0;
            means.into_iter().map(|r| (r / var, w)).collect()
        } else {
            vec![(1.0 / var, var)]
        };
        let part_rate = self.part_rate;
        let m = self.data.columns.len();
        let n_states = self.pi.len();

        // Compute per-kernel marginal site log-likelihood log P(site j | kernel k) (without w_k).
        let eval_kernel = |k_idx: usize| -> Vec<f64> {
            let kernel = &self.kernels[k_idx].0;
            let pi_k: Vec<f64> = kernel.root.iter().map(|&r| r * r).collect();
            let mut rate_logs: Vec<Vec<f64>> = Vec::with_capacity(base_rates.len());
            for &(r, rw) in &base_rates {
                let mut scale = vec![rw.ln(); m];
                let mut pruning = Pruning {
                    block: self,
                    kernel,
                    tree: t,
                    links: &links,
                    rate: r * part_rate,
                    scale: &mut scale,
                };
                let xa = pruning.plain(a, b);
                let xb_raw = (b >= t.n).then(|| pruning.plain(b, a));
                let xb = pruning.project(b, length, xb_raw.as_ref());
                let mut logs = Vec::with_capacity(m);
                for (j, &s) in scale.iter().enumerate() {
                    let mut sum = 0.0;
                    for i in 0..n_states {
                        sum += pi_k[i] * xa[(i, j)] * xb[(i, j)];
                    }
                    logs.push(s + sum.max(0.0).ln());
                }
                rate_logs.push(logs);
            }
            // Combine rate classes + component-specific invariant contribution into log L_{k,j}.
            let mut out = Vec::with_capacity(m);
            for (j, (col, _)) in self.data.columns.iter().enumerate() {
                let inv_log = if pinv > 0.0 {
                    let shared = col.iter().fold(u32::MAX, |acc, &mask| acc & mask);
                    let p_inv: f64 = pi_k
                        .iter()
                        .enumerate()
                        .filter(|&(i, _)| shared & (1 << i) != 0)
                        .map(|(_, &p)| p)
                        .sum();
                    if p_inv > 0.0 {
                        (pinv * p_inv).ln()
                    } else {
                        f64::NEG_INFINITY
                    }
                } else {
                    f64::NEG_INFINITY
                };
                let mx = rate_logs.iter().fold(inv_log, |acc, v| acc.max(v[j]));
                if !mx.is_finite() {
                    out.push(f64::NEG_INFINITY);
                    continue;
                }
                let mut sum = (inv_log - mx).exp();
                for v in &rate_logs {
                    sum += (v[j] - mx).exp();
                }
                out.push(mx + sum.ln());
            }
            out
        };

        if k_count > 1 && rayon::current_num_threads() > 1 {
            (0..k_count).into_par_iter().map(eval_kernel).collect()
        } else {
            (0..k_count).map(eval_kernel).collect()
        }
    }

    pub(crate) fn posterior_site_frequencies(&self, t: &Tree) -> Vec<[f64; 20]> {
        let comp_ll = self.kernel_site_log_likelihoods(t);
        let k_count = self.kernels.len();
        let m = self.data.columns.len();
        let log_w: Vec<f64> = self
            .kernels
            .iter()
            .map(|&(_, w)| w.max(1e-12).ln())
            .collect();
        let pis: Vec<[f64; 20]> = self
            .kernels
            .iter()
            .map(|(kern, _)| std::array::from_fn(|i| kern.root[i] * kern.root[i]))
            .collect();
        let mut out = Vec::with_capacity(m);
        for j in 0..m {
            let mut mx = f64::NEG_INFINITY;
            for k in 0..k_count {
                let v = log_w[k] + comp_ll[k][j];
                if v > mx {
                    mx = v;
                }
            }
            let mut freq = [0.0_f64; 20];
            if mx.is_finite() {
                let mut denom = 0.0;
                for k in 0..k_count {
                    let post = (log_w[k] + comp_ll[k][j] - mx).exp();
                    denom += post;
                    for i in 0..20 {
                        freq[i] += post * pis[k][i];
                    }
                }
                if denom > 0.0 {
                    for f in &mut freq {
                        *f = (*f / denom).max(1e-6);
                    }
                } else {
                    freq = [0.05; 20];
                }
            } else {
                freq = [0.05; 20];
            }
            let s: f64 = freq.iter().sum();
            for f in &mut freq {
                *f /= s;
            }
            out.push(freq);
        }
        out
    }

    fn optimize_mixture_weights(&mut self, t: &Tree) {
        let k_count = self.kernels.len();
        if k_count <= 1 {
            return;
        }
        let n_states = self.pi.len();
        let comp_ll = self.kernel_site_log_likelihoods(t);

        let mut weights: Vec<f64> = self.kernels.iter().map(|&(_, w)| w.max(1e-6)).collect();
        let mut next_w = vec![0.0; k_count];
        let total_sites: f64 = self.data.columns.iter().map(|(_, w)| *w as f64).sum();
        for _ in 0..50 {
            next_w.fill(0.0);
            let log_w: Vec<f64> = weights.iter().map(|&w| w.ln()).collect();
            for (j, (_, site_w)) in self.data.columns.iter().enumerate() {
                let mut mx = f64::NEG_INFINITY;
                for k in 0..k_count {
                    let v = log_w[k] + comp_ll[k][j];
                    if v > mx {
                        mx = v;
                    }
                }
                if !mx.is_finite() {
                    continue;
                }
                let mut denom = 0.0;
                for k in 0..k_count {
                    denom += (log_w[k] + comp_ll[k][j] - mx).exp();
                }
                if denom > 0.0 {
                    let scale_j = (*site_w as f64) / denom;
                    for k in 0..k_count {
                        next_w[k] += scale_j * (log_w[k] + comp_ll[k][j] - mx).exp();
                    }
                }
            }
            let mut sum = 0.0;
            for w in &mut next_w {
                *w = (*w / total_sites).max(1e-6);
                sum += *w;
            }
            let mut max_diff = 0.0_f64;
            for (old, new) in weights.iter_mut().zip(&next_w) {
                let norm = *new / sum;
                max_diff = max_diff.max((*old - norm).abs());
                *old = norm;
            }
            if max_diff < 1e-7 {
                break;
            }
        }
        // Apply updated weights and recompute weighted equilibrium pi and invariant probabilities.
        self.pi.fill(0.0);
        for ((k, w_slot), &w) in self.kernels.iter_mut().zip(&weights) {
            *w_slot = w;
            for i in 0..n_states {
                self.pi[i] += w * k.root[i] * k.root[i];
            }
        }
        let pi_sum: f64 = self.pi.iter().sum();
        for p in &mut self.pi {
            *p /= pi_sum;
        }
        for (j, (col, _)) in self.data.columns.iter().enumerate() {
            let shared = col.iter().fold(u32::MAX, |acc, &mask| acc & mask);
            self.invariant[j] = self
                .pi
                .iter()
                .enumerate()
                .filter(|&(i, _)| shared & (1 << i) != 0)
                .map(|(_, &p)| p)
                .sum();
        }
    }

    fn from_dna_model(model: &str, data: Patterns, m: &crate::ml::Model) -> Self {
        let mut blk = Self::new(model, data);
        blk.pi = m.pi.as_slice().to_vec();
        // ml::Model stores upper-triangle order [AC, AG, AT, CG, CT, GT],
        // whereas linked::Kernel uses lower-triangle order [AC, AG, CG, AT, CT, GT].
        blk.rates = vec![
            m.rates[0], m.rates[1], m.rates[3], m.rates[2], m.rates[4], m.rates[5],
        ];
        blk.alpha = m.alpha;
        blk.pinv = m.pinv;
        blk.rebuild_single_kernel();
        blk
    }

    fn rebuild_single_kernel(&mut self) {
        self.kernels[0].0 = Kernel::new(&self.pi, &self.rates);
        for (j, (col, _)) in self.data.columns.iter().enumerate() {
            let shared = col.iter().fold(u32::MAX, |acc, &mask| acc & mask);
            self.invariant[j] = self
                .pi
                .iter()
                .enumerate()
                .filter(|&(i, _)| shared & (1 << i) != 0)
                .map(|(_, &p)| p)
                .sum();
        }
    }

    fn set_freq_state(&mut self, k: usize, val: f64) {
        let clamped = val.clamp(1e-4, 0.999);
        let old_other = (1.0 - self.pi[k]).max(1e-9);
        let ratio = (1.0 - clamped) / old_other;
        for (i, p) in self.pi.iter_mut().enumerate() {
            if i == k {
                *p = clamped;
            } else {
                *p = (*p * ratio).max(1e-4);
            }
        }
        let sum: f64 = self.pi.iter().sum();
        for p in &mut self.pi {
            *p /= sum;
        }
        self.rebuild_single_kernel();
    }

    fn update(&mut self, t: &Tree) {
        if self.opt_weights && self.kernels.len() > 1 {
            self.optimize_mixture_weights(t);
        }
        let max_cycles = if self.groups.len() >= 3 || self.opt_freqs {
            2
        } else {
            1
        };
        let mut cur = if max_cycles > 1 {
            self.score(t)
        } else {
            f64::NEG_INFINITY
        };
        for _ in 0..max_cycles {
            let before = cur;
            for group in self.groups.clone() {
                let mut cand = self.rates.clone();
                let best = maximize_local(cand[group[0]], 0.01, 100., 2e-4, 16, |v| {
                    let mut r = self.rates.clone();
                    for &i in &group {
                        r[i] = v;
                    }
                    self.kernels[0].0 = Kernel::new(&self.pi, &r);
                    self.score(t)
                });
                for i in group {
                    cand[i] = best;
                }
                self.kernels[0].0 = Kernel::new(&self.pi, &cand);
                self.rates = cand;
            }
            if self.groups.len() >= 2 {
                // Jointly rescale all free rate groups relative to the fixed reference rate(s).
                let base_rates = self.rates.clone();
                let groups = self.groups.clone();
                let best_s = maximize_local(1.0, 0.02, 50.0, 2e-4, 16, |s| {
                    let mut r = base_rates.clone();
                    for g in &groups {
                        for &idx in g {
                            r[idx] = (r[idx] * s).clamp(1e-3, 100.0);
                        }
                    }
                    self.kernels[0].0 = Kernel::new(&self.pi, &r);
                    self.score(t)
                });
                for g in &groups {
                    for &idx in g {
                        self.rates[idx] = (self.rates[idx] * best_s).clamp(1e-3, 100.0);
                    }
                }
                self.kernels[0].0 = Kernel::new(&self.pi, &self.rates);
            }
            if self.opt_freqs && self.kernels.len() == 1 {
                let n_states = self.pi.len();
                for k in 0..n_states {
                    let x = self.pi[k];
                    let mut trial = self.clone();
                    let opt = maximize_local(x, 1e-4, 0.98, 2e-4, 16, |v| {
                        trial.pi.clone_from(&self.pi);
                        trial.set_freq_state(k, v);
                        trial.score(t)
                    });
                    self.set_freq_state(k, opt);
                }
            }
            if let Some(a) = self.alpha {
                let best = maximize_local(a, 0.1, 50., 2e-4, 16, |v| {
                    self.alpha = Some(v);
                    self.score(t)
                });
                self.alpha = Some(best);
            }
            if let Some(mut cats) = self.freerate.clone() {
                let k = cats.len();
                // Coordinate ascent over relative category rates and weights with renormalization.
                for idx in 0..k {
                    let base_r = cats[idx].0.max(1e-3);
                    let best_r = maximize_local(base_r, 1e-3, 50.0, 2e-4, 16, |v| {
                        let mut trial = cats.clone();
                        trial[idx].0 = v;
                        normalize_freerate(&mut trial);
                        self.freerate = Some(trial);
                        self.score(t)
                    });
                    cats[idx].0 = best_r;
                    normalize_freerate(&mut cats);
                }
                for idx in 0..k {
                    let base_w = cats[idx].1.max(1e-3);
                    let best_w = maximize_local(base_w, 1e-3, 0.99, 2e-4, 16, |v| {
                        let mut trial = cats.clone();
                        trial[idx].1 = v;
                        normalize_freerate(&mut trial);
                        self.freerate = Some(trial);
                        self.score(t)
                    });
                    cats[idx].1 = best_w;
                    normalize_freerate(&mut cats);
                }
                cats.sort_by(|a, b| a.0.total_cmp(&b.0));
                self.freerate = Some(cats);
            }
            if let Some(p) = self.pinv {
                let mut score = |v| {
                    self.pinv = Some(v);
                    self.score(t)
                };
                let best = maximize_local(p.max(1e-6), 1e-6, 0.99, 2e-4, 16, &mut score);
                self.pinv = Some(if score(0.) >= score(best) { 0. } else { best });
            }
            if max_cycles > 1 {
                cur = self.score(t);
                if cur - before < 5e-3 {
                    break;
                }
            }
        }
    }
}

// Keep a bracket in branch-length space. A failed step hands the
// best observed length to the original bounded logarithmic search.
fn newton_edge(
    start: f64,
    mut eval: impl FnMut(f64) -> Option<[f64; 3]>,
) -> Result<(f64, f64), f64> {
    let (mut lo, mut hi) = (1e-7, 10.);
    let mut x = start.clamp(lo, hi);
    let mut best = (x, f64::NEG_INFINITY);
    for _ in 0..10 {
        let [score, g, h] = eval(x).ok_or(best.0)?;
        if score < best.1 {
            return Err(best.0);
        }
        best = (x, score);
        if g.abs() < 1e-8 || (x == lo && g < 0.) || (x == hi && g > 0.) {
            return Ok(best);
        }
        if h >= -1e-14 {
            return Err(x);
        }
        if g > 0. {
            lo = x;
        } else {
            hi = x;
        }
        let delta = -g / h;
        if delta.abs() < 1e-10 * (1. + x) || delta * g < 1e-9 {
            return Ok(best);
        }
        let next = x + delta;
        x = if next <= lo && lo > 1e-7 || next >= hi && hi < 10. {
            (lo + hi) * 0.5
        } else {
            next.clamp(lo, hi)
        };
    }
    Err(best.0)
}

fn optimize(t: &mut Tree, blocks: &[Block], e: usize, caches: &mut [BlockCache]) -> f64 {
    let links = adjacency(t);
    optimize_with_links(t, &links, blocks, e, caches)
}

fn optimize_with_links(
    t: &mut Tree,
    links: &[[(usize, usize); 3]],
    blocks: &[Block],
    e: usize,
    caches: &mut [BlockCache],
) -> f64 {
    let terms: Vec<_> = blocks
        .iter()
        .zip(caches)
        .map(|(b, c)| b.terms_with_links(t, links, e, c))
        .collect();
    let f = |x| blocks.iter().zip(&terms).map(|(b, c)| b.eval(c, x)).sum();
    let initial = t.edges[e].length;
    let protein = blocks.iter().all(|b| b.pi.len() == 20);
    let fitted = if !cfg!(feature = "reference") {
        newton_edge(initial, |x| {
            let mut total = [0.; 3];
            for (b, c) in blocks.iter().zip(&terms) {
                let v = b.derivatives(c, x)?;
                for j in 0..3 {
                    total[j] += v[j];
                }
            }
            total.iter().all(|v| v.is_finite()).then_some(total)
        })
    } else {
        Err(initial)
    };
    let (mut length, mut score) = fitted.unwrap_or_else(|start| {
        let x = maximize(start, 1e-7, 10., f);
        (x, f(x))
    });
    // The mixture can have separated maxima. Probe the entire domain
    // and refine a better basin without discarding the local optimum.
    if protein
        && blocks
            .iter()
            .any(|b| b.alpha.is_some() && b.pinv.is_some_and(|p| p > 0.))
    {
        const GRID: [f64; 17] = [
            1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.,
            3., 10.,
        ];
        let sampled = GRID.map(f);
        for (i, &center) in sampled.iter().enumerate() {
            let left = i.saturating_sub(1);
            let right = (i + 1).min(GRID.len() - 1);
            if !center.is_finite()
                || center < sampled[left]
                || center < sampled[right]
                || (center == sampled[left] && center == sampled[right])
            {
                continue;
            }
            if (GRID[left]..=GRID[right]).contains(&length) && score >= center {
                continue;
            }
            let x = maximize(GRID[i], GRID[left], GRID[right], f);
            let value = f(x);
            if value.is_finite() && value > score {
                length = x;
                score = value;
            }
        }
    }
    t.edges[e].length = length;
    score
}

// Refresh a single internal node away from `parent` once its two children
// are already up-to-date in `caches`. Keeps Euler-tour sweeps O(n) total.
fn refresh_node(
    t: &Tree,
    blocks: &[Block],
    links: &[[(usize, usize); 3]],
    caches: &mut [BlockCache],
    u: usize,
    parent: usize,
) {
    if u < t.n {
        return;
    }
    let mut children = links[u - t.n]
        .into_iter()
        .filter(|&(v, _)| v != parent)
        .map(|(v, e)| (v, t.edges[e].length));
    let kids = [children.next().unwrap(), children.next().unwrap()];
    for (b, block_cache) in blocks.iter().zip(caches.iter_mut()) {
        if block_cache.is_empty() {
            continue;
        }
        let rate_spec = b.rate_classes();
        let part_rate = b.part_rate;
        let update = |((kernel_idx, r, _), entries): ((usize, f64, f64), &mut ClassCache)| {
            let kernel = b.matrix(kernel_idx);
            let pruning = Pruning {
                block: b,
                kernel,
                tree: t,
                links,
                rate: r * part_rate,
                scale: &mut [],
            };
            pruning.rebuild(u, kids, entries);
        };
        if rate_spec.len() > 1
            && (b.data.columns.len() >= 256
                || (t.n >= 256 && b.data.columns.len() >= 96)
                || (b.kernels.len() >= 10 && b.data.columns.len() >= 16))
            && b.primary_kernel().root.len() == 20
            && rayon::current_num_threads() > 1
        {
            rate_spec
                .into_par_iter()
                .zip(block_cache.par_iter_mut())
                .for_each(update);
        } else {
            rate_spec
                .into_iter()
                .zip(block_cache.iter_mut())
                .for_each(update);
        }
    }
}

fn sweep_walk(
    t: &mut Tree,
    blocks: &[Block],
    links: &[[(usize, usize); 3]],
    caches: &mut [BlockCache],
    u: usize,
    parent: usize,
    score: &mut f64,
) {
    let mut kids = [(0usize, 0usize); 3];
    let mut count = 0;
    for &(v, e) in &links[u - t.n] {
        if v != parent {
            kids[count] = (v, e);
            count += 1;
        }
    }
    for &(v, e) in &kids[..count] {
        *score = optimize_with_links(t, links, blocks, e, caches);
        if v >= t.n {
            sweep_walk(t, blocks, links, caches, v, u, score);
            refresh_node(t, blocks, links, caches, v, u);
        }
    }
}

fn sweep(t: &mut Tree, blocks: &[Block]) -> f64 {
    let mut caches = cache(blocks, 1);
    let mut score = f64::NEG_INFINITY;
    if cfg!(feature = "reference") || caches.iter().all(Vec::is_empty) {
        for e in 0..t.edges.len() {
            score = optimize(t, blocks, e, &mut caches);
        }
        return score;
    }
    let links = adjacency(t);
    sweep_walk(t, blocks, &links, &mut caches, t.n, usize::MAX, &mut score);
    score
}

fn refine_rates(tree: &mut Tree, blocks: &mut [Block]) {
    let single = blocks.len() == 1;
    let mut improved = false;
    for b in blocks.iter_mut() {
        let (Some(a), Some(p)) = (b.alpha, b.pinv) else {
            continue;
        };
        let initial = b.score(tree);
        let (t, x, y, value) = crate::ml::joint_rates(tree, a, p, initial, single, |t, x, y| {
            b.alpha = Some(x);
            b.pinv = Some(y);
            b.score(t)
        });
        b.alpha = Some(x);
        b.pinv = Some(y);
        if value > initial {
            *tree = t;
            improved = true;
        }
    }
    if improved {
        let total = |t: &Tree| blocks.iter().map(|b| b.score(t)).sum::<f64>();
        let mut trial = tree.clone();
        sweep(&mut trial, blocks);
        let value = total(&trial);
        if value.is_finite() && value > total(tree) {
            *tree = trial;
        }
    }
}

fn dfs_internal_edges(t: &Tree) -> Vec<usize> {
    let links = adjacency(t);
    let mut out = Vec::with_capacity(t.n.saturating_sub(3));
    let mut stack = vec![(t.n, usize::MAX)];
    while let Some((u, parent)) = stack.pop() {
        for &(v, e) in &links[u - t.n] {
            if v != parent && v >= t.n {
                out.push(e);
                stack.push((v, u));
            }
        }
    }
    out
}

// Evaluate NNI in DFS-ordered chunks for cache locality, then restore the
// original edge comparison order so scheduling never affects tie breaking.
fn rank_nni(t: &Tree, b: &[Block]) -> Vec<Nni> {
    let edges = dfs_internal_edges(t);
    if edges.is_empty() {
        return Vec::new();
    }
    let available = cache_budget_mib(2) as u128 * 1024 * 1024 / b[0].concurrent_starts as u128;
    let workers = ranking_workers(b, usize::MAX)
        .min((available / cache_bytes(b).max(1)).max(1) as usize)
        .min(edges.len());
    let span = edges.len().div_ceil(workers);
    let run = |chunk: &[usize]| {
        let mut caches = cache(b, workers);
        let mut values = Vec::with_capacity(chunk.len() * 2);
        for &e in chunk {
            for (i, (mut trial, _)) in t.around(e).into_iter().enumerate() {
                let value = optimize(&mut trial, b, e, &mut caches);
                values.push(Nni::new(e, i, trial.edges[e].length, value));
            }
        }
        values
    };
    let mut out: Vec<_> = if workers == 1 {
        run(&edges)
    } else {
        edges.par_chunks(span).flat_map(run).collect()
    };
    out.sort_by_key(|r| (r.edge, r.index));
    out
}

fn nni(t: &Tree, b: &[Block], score: &mut f64) -> Option<Tree> {
    let mut best = None;
    for r in rank_nni(t, b) {
        if r.score > *score + 1e-8 {
            *score = r.score;
            best = Some((r.edge, r.index, r.length));
        }
    }
    best.map(|(e, i, length)| {
        let (mut other, _) = t.around(e).swap_remove(i);
        other.edges[e].length = length;
        other
    })
}

fn polish(tree: &mut Tree, b: &[Block], score: &mut f64) {
    let total = |t: &Tree| b.iter().map(|x| x.score(t)).sum::<f64>();
    let sites: usize = b
        .iter()
        .flat_map(|x| &x.data.columns)
        .map(|(_, w)| *w)
        .sum();
    // Preserve the original three rounds before widening the shortlist.
    let mut rounds = 0;
    let wide = (tree.n / 6).clamp(64, 768);
    while rounds < if sites <= 256 { 8 } else { 3 } {
        let limit = if rounds < 3 { 32 } else { wide };
        rounds += 1;
        let ranked = rank_nni(tree, b);
        let mut caches = cache(b, 1);
        let Some(next) = tree.batch_nni(
            ranked,
            limit,
            score,
            |trial, e| {
                let mut value = f64::NEG_INFINITY;
                for id in trial.local_edges(e) {
                    value = optimize(trial, b, id, &mut caches);
                }
                value
            },
            total,
        ) else {
            if sites <= 256 && limit == 32 {
                rounds = 3;
                continue;
            }
            break;
        };
        drop(caches);
        *tree = next;
        let mut trial = tree.clone();
        sweep(&mut trial, b);
        let value = total(&trial);
        if value.is_finite() && value > *score {
            *score = value;
            *tree = trial;
        }
    }
}

// Look one internal edge beyond an NNI optimum. The five subtrees admit
// 15 resolutions including the current tree. Rank with two edge fits,
// then re-fit all seven edges and recompute likelihood from scratch.
fn paired_protein(tree: &Tree, blocks: &[Block], score: f64) -> Option<(Tree, f64)> {
    let moves = tree.pair_moves(if tree.n >= 1000 { 16 } else { usize::MAX });
    let available = cache_budget_mib(2) as u128 * 1024 * 1024 / blocks[0].concurrent_starts as u128;
    let workers = ranking_workers(blocks, usize::MAX)
        .min((available / cache_bytes(blocks).max(1)).max(1) as usize)
        .min(moves.len().max(1));
    let span = moves.len().div_ceil(workers).max(1);
    let mut ranked: Vec<_> = moves
        .par_chunks(span)
        .enumerate()
        .flat_map_iter(|(chunk, part)| {
            let mut caches = cache(blocks, workers);
            part.iter().enumerate().map(move |(offset, patch)| {
                let (i, j) = (&patch.i, &patch.j);
                let mut t = patch.apply(tree);
                optimize(&mut t, blocks, *i, &mut caches);
                let value = optimize(&mut t, blocks, *j, &mut caches);
                (
                    value,
                    chunk * span + offset,
                    t.edges[*i].length,
                    t.edges[*j].length,
                )
            })
        })
        .filter(|r| r.0.is_finite())
        .collect();
    ranked.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.cmp(&y.1)));
    let mut best = None;
    let mut high = score;
    let mut caches = cache(blocks, 1);
    for (_, idx, a, b) in ranked.into_iter().take(24) {
        let patch = &moves[idx];
        let (i, j, boundary) = (&patch.i, &patch.j, &patch.boundary);
        let mut t = patch.apply(tree);
        t.edges[*i].length = a;
        t.edges[*j].length = b;
        for e in boundary.iter().copied().chain([*i, *j]) {
            optimize(&mut t, blocks, e, &mut caches);
        }
        let value = blocks.iter().map(|x| x.score(&t)).sum::<f64>();
        if value.is_finite() && value > high + 1e-6 {
            high = value;
            best = Some((t, value));
        }
    }
    best
}

fn gappy_protein(tree: &Tree, b: &[Block]) -> bool {
    if !(32..=128).contains(&tree.n)
        || b.iter().any(|x| x.pi.len() != 20)
        || b.iter().map(|x| x.data.columns.len()).sum::<usize>() > 512
    {
        return false;
    }
    let mut missing = 0;
    let mut count = 0;
    for (column, w) in b.iter().flat_map(|x| &x.data.columns) {
        missing += column.iter().filter(|&&m| m == (1 << 20) - 1).count() * w;
        count += column.len() * w;
    }
    missing * 10 >= count
}

fn refine_gappy(tree: &mut Tree, b: &mut [Block], score: &mut f64) {
    let total = |t: &Tree, blocks: &[Block]| blocks.iter().map(|x| x.score(t)).sum::<f64>();
    for round in 0..3 {
        let previous: Vec<_> = b.iter().map(|x| (x.alpha, x.pinv)).collect();
        for x in b.iter_mut() {
            x.update(tree);
        }
        let mut trial = tree.clone();
        sweep(&mut trial, b);
        let value = total(&trial, b);
        if value.is_finite() && value > *score {
            *tree = trial;
            *score = value;
        } else {
            for (x, (a, p)) in b.iter_mut().zip(previous) {
                x.alpha = a;
                x.pinv = p;
            }
        }
        if round == 2 {
            break;
        }
        let Some((next, value)) = paired_protein(tree, b, *score) else {
            break;
        };
        *tree = next;
        *score = value;
        polish(tree, b, score);
    }
}

// One cache per contiguous batch, reused between bands while the model
// stays fixed. Grouping by cut preserves the detached subtree. Return
// scores in sampling order so scheduling never affects tie breaking.
struct SprWorkspace {
    slots: Vec<Vec<BlockCache>>,
}
impl SprWorkspace {
    fn new(blocks: &[Block]) -> Self {
        let bytes = cache_bytes(blocks).max(1);
        let available =
            cache_budget_mib(2) as u128 * 1024 * 1024 / blocks[0].concurrent_starts as u128;
        let workers =
            ranking_workers(blocks, usize::MAX).min(((available / bytes).max(1)) as usize);
        Self {
            slots: (0..workers).map(|_| cache(blocks, workers)).collect(),
        }
    }

    fn rank(&mut self, blocks: &[Block], moves: &mut [(Tree, usize)]) -> Vec<f64> {
        let mut order: Vec<_> = moves.iter_mut().enumerate().collect();
        order.sort_by_key(|(_, (_, cut))| *cut);
        let span = order.len().div_ceil(self.slots.len()).max(1);
        let ranked: Vec<_> = order
            .par_chunks_mut(span)
            .zip(self.slots.par_iter_mut())
            .flat_map_iter(|(part, cache)| {
                part.iter_mut()
                    .map(move |(idx, (tree, cut))| (*idx, optimize(tree, blocks, *cut, cache)))
            })
            .collect();
        let mut result = vec![f64::NEG_INFINITY; moves.len()];
        for (i, s) in ranked {
            result[i] = s;
        }
        result
    }

    fn refit(&mut self, blocks: &[Block], trial: &mut Tree, cut: usize) {
        let [a, c] = trial.edges[cut].ends;
        let nearby: Vec<_> = trial
            .children(a, c)
            .chain(trial.children(c, a))
            .map(|(_, i)| i)
            .collect();
        for id in nearby.into_iter().chain([cut]) {
            optimize(trial, blocks, id, &mut self.slots[0]);
        }
    }
}

// Canonical rooted encoding of an unrooted labelled binary tree. Root
// on tip zero and order sibling subtrees by their minimum tip. A token
// n marks a fork, so neither branch lengths nor node IDs affect the key.
pub(crate) fn topology_key(tree: &Tree) -> Vec<usize> {
    let n = tree.n;
    let links = adjacency(tree);
    let mut parent = vec![usize::MAX; 2 * n - 2];
    let root = tree.children(0, usize::MAX).next().unwrap().0;
    parent[root] = 0;
    let mut order = vec![root];
    let mut i = 0;
    while i < order.len() {
        let u = order[i];
        if u >= n {
            for (v, _) in links[u - n] {
                if v != parent[u] {
                    parent[v] = u;
                    order.push(v);
                }
            }
        }
        i += 1;
    }
    let mut minimum: Vec<_> = (0..2 * n - 2).collect();
    for &u in order.iter().rev() {
        minimum[parent[u]] = minimum[parent[u]].min(minimum[u]);
    }
    let mut stack = vec![root];
    let mut key = Vec::with_capacity(order.len());
    while let Some(u) = stack.pop() {
        key.push(u.min(n));
        if u >= n {
            let mut children = links[u - n].iter().map(|x| x.0).filter(|&v| v != parent[u]);
            let (a, b) = (children.next().unwrap(), children.next().unwrap());
            stack.extend(if minimum[a] < minimum[b] {
                [b, a]
            } else {
                [a, b]
            });
        }
    }
    key
}

// Root both binary trees on leaf zero. In the first tree's leaf order
// each clade occupies a contiguous interval. A second clade matches it
// exactly iff its interval is present and contains no holes.
fn separated(a: &[usize], b: &[usize], n: usize) -> bool {
    let mut position = vec![0; n];
    for (i, &tip) in a.iter().filter(|&&x| x < n).enumerate() {
        position[tip] = i;
    }
    let mut intervals = HashSet::new();
    let mut stack = Vec::new();
    let mut missing = 0;
    for (index, key) in [a, b].into_iter().enumerate() {
        stack.clear();
        for &token in key.iter().rev() {
            if token < n {
                let p = position[token];
                stack.push((p, p, 1usize));
                continue;
            }
            let (x, y, k) = stack.pop().unwrap();
            let (u, v, l) = stack.pop().unwrap();
            let range = (x.min(u), y.max(v));
            stack.push((range.0, range.1, k + l));
            if index == 0 {
                intervals.insert(range);
            } else if range.1 - range.0 + 1 != k + l || !intervals.contains(&range) {
                missing += 1;
                // Each unmatched split contributes two to symmetric RF.
                if missing == 2 {
                    return true;
                }
            }
        }
    }
    false
}

fn diverse_pool(mut ranked: Vec<(f64, Tree)>) -> Vec<(f64, Tree)> {
    ranked.sort_by(|x, y| y.0.total_cmp(&x.0));
    let mut chosen = Vec::new();
    let mut keys: Vec<Vec<usize>> = Vec::new();
    let mut reserve = Vec::new();
    let mut seen = HashSet::new();
    for item in ranked {
        let n = item.1.n;
        let key = topology_key(&item.1);
        if !seen.insert(key.clone()) {
            continue;
        }
        if keys.iter().all(|other| separated(other, &key, n)) {
            keys.push(key);
            chosen.push(item);
            if chosen.len() == 3 {
                break;
            }
        } else if reserve.len() < 2 {
            reserve.push(item);
        }
    }
    chosen.extend(reserve.into_iter().take(3 - chosen.len()));
    chosen
}

// Keep NJ as the first start. Give each subsequent start its own stream
// and perturb the original tree, never the winner of a previous search.
fn protein_starts(nj: Tree, count: usize, rep: u64) -> Vec<Tree> {
    if count == 1 || nj.n < 5 {
        return nj.starts(count);
    }
    let mut keys = HashSet::from([topology_key(&nj)]);
    let mut starts = vec![nj];
    for index in 1..count {
        let seed = 0x53505200 ^ rep.rotate_left(32) ^ index as u64;
        let mut rng = StdRng::seed_from_u64(seed);
        for _ in 0..32 {
            let mut t = starts[0].clone();
            for _ in 0..rng.gen_range(2..=5) {
                if let Some((next, _)) = t.spr_band(1, 5, 1, &mut rng).pop() {
                    t = next;
                }
            }
            if keys.insert(topology_key(&t)) {
                starts.push(t);
                break;
            }
        }
        if starts.len() <= index {
            break;
        }
    }
    starts
}

type Pool = Vec<(f64, Tree)>;

fn spr_candidates(
    parent: &Tree,
    radius: usize,
    rng: &mut StdRng,
    blocks: &[Block],
    workspace: &mut SprWorkspace,
) -> Pool {
    let mut trials = parent.spr_band(2, radius, 48, rng);
    let estimates = workspace.rank(blocks, &mut trials);
    let mut ranked: Vec<_> = trials
        .into_iter()
        .zip(estimates)
        .filter(|(_, s)| s.is_finite())
        .collect();
    ranked.sort_by(|x, y| y.1.total_cmp(&x.1));
    let mut seen = HashSet::new();
    let mut out = Vec::with_capacity(8);
    for ((mut trial, cut), _) in ranked {
        if out.len() == 8 {
            break;
        }
        if !seen.insert(topology_key(&trial)) {
            continue;
        }
        workspace.refit(blocks, &mut trial, cut);
        let value = blocks.iter().map(|x| x.score(&trial)).sum::<f64>();
        if value.is_finite() {
            out.push((value, trial));
        }
    }
    out
}

fn stochastic_spr(tree: &mut Tree, blocks: &[Block], score: &mut f64, seed: u64) {
    if tree.n < 5 {
        return;
    }
    let mut pool = vec![(*score, tree.clone())];
    let mut rng = StdRng::seed_from_u64(seed);
    let mut workspace = SprWorkspace::new(blocks);
    for radius in [5, 9, 12] {
        let mut next = pool.clone();
        for (_, parent) in &pool {
            next.extend(spr_candidates(
                parent,
                radius,
                &mut rng,
                blocks,
                &mut workspace,
            ));
        }
        pool = diverse_pool(next);
    }
    drop(workspace);
    let (value, mut winner) = pool.swap_remove(0);
    if value > *score + 1e-6 {
        *tree = winner.clone();
        *score = value;
        sweep(&mut winner, blocks);
        let exact = blocks.iter().map(|x| x.score(&winner)).sum::<f64>();
        if exact.is_finite() && exact > *score {
            *tree = winner;
            *score = exact;
        }
    }
}

fn adaptive_spr(tree: &mut Tree, b: &[Block], score: &mut f64) {
    let total = |t: &Tree| b.iter().map(|x| x.score(t)).sum::<f64>();
    // Ranking and local fitting callbacks run sequentially.
    let workspace = std::cell::RefCell::new(SprWorkspace::new(b));
    let accepted = tree.adaptive_spr(
        score,
        |_, moves| workspace.borrow_mut().rank(b, moves),
        |trial, cut| workspace.borrow_mut().refit(b, trial, cut),
        total,
    );
    drop(workspace);
    if accepted > 0 {
        let mut trial = tree.clone();
        sweep(&mut trial, b);
        let value = total(&trial);
        if value.is_finite() && value > *score {
            *score = value;
            *tree = trial;
        }
    }
}

/// Iterated wide-radius lazy SPR + stochastic NNI ratchet escape for short, noisy
/// multi-taxon protein domains (e.g. Pfam domains with many taxa and <= 400 unique
/// patterns) where shallow SPR leaves substantial likelihood on the table.
fn deep_protein_spr(tree: &mut Tree, b: &mut [Block], score: &mut f64, seed: u64) {
    const BANDS: [(usize, usize); 3] = [(2, 4), (5, 10), (11, 24)];
    let mut rng = StdRng::seed_from_u64(seed);
    let run_spr_cycle = |tree: &mut Tree,
                         b: &mut [Block],
                         score: &mut f64,
                         rng: &mut StdRng,
                         limit: usize,
                         max_steps: usize|
     -> usize {
        let mut workspace = SprWorkspace::new(b);
        let mut band = 0usize;
        let mut accepted = 0usize;
        for _ in 0..max_steps {
            if band >= BANDS.len() {
                break;
            }
            let (lo, hi) = BANDS[band];
            let mut trials = tree.spr_band(lo, hi, limit, rng);
            if trials.is_empty() {
                band += 1;
                continue;
            }
            let estimates = workspace.rank(b, &mut trials);
            let cutoff = *score - 4.0;
            let mut order: Vec<usize> = (0..estimates.len())
                .filter(|&i| estimates[i].is_finite() && estimates[i] >= cutoff)
                .collect();
            order.sort_by(|&i, &j| estimates[j].total_cmp(&estimates[i]));
            let mut best: Option<(Tree, f64)> = None;
            let mut high = *score;
            for idx in order.into_iter().take(20) {
                let (trial, cut) = &mut trials[idx];
                workspace.refit(b, trial, *cut);
                let value: f64 = b.iter().map(|x| x.score(trial)).sum();
                if value.is_finite() && value > high + 1e-4 {
                    high = value;
                    best = Some((trial.clone(), value));
                }
            }
            if let Some((winner, value)) = best {
                *tree = winner;
                *score = value;
                accepted += 1;
                if accepted.is_multiple_of(3) {
                    polish(tree, b, score);
                }
                band = 0;
            } else {
                if accepted > 0 && band == 0 {
                    polish(tree, b, score);
                }
                band += 1;
            }
        }
        drop(workspace);
        if accepted > 0 {
            polish(tree, b, score);
            for x in b.iter_mut() {
                x.update(tree);
            }
            let mut trial = tree.clone();
            sweep(&mut trial, b);
            let exact: f64 = b.iter().map(|x| x.score(&trial)).sum();
            if exact.is_finite() && exact > *score {
                *tree = trial;
                *score = exact;
            }
        }
        accepted
    };

    // Phase A: Wide-radius lazy SPR cycles until convergence.
    for _ in 0..4 {
        let start_score = *score;
        let accepted = run_spr_cycle(tree, b, score, &mut rng, 1536, 60);
        if accepted == 0 || *score - start_score < 0.5 {
            break;
        }
    }

    // Phase B: Stochastic NNI perturbation ratchet (3 escape rounds) to jump local valleys.
    let k_pert = (tree.n / 5).clamp(4, 16);
    for _ in 0..3 {
        let mut trial = tree.clone();
        let internal = dfs_internal_edges(&trial);
        if internal.is_empty() {
            break;
        }
        for _ in 0..k_pert {
            let e = internal[rng.gen_range(0..internal.len())];
            let mut alts = trial.around(e);
            if !alts.is_empty() {
                let pick = rng.gen_range(0..alts.len());
                let (mut next, _) = alts.swap_remove(pick);
                if next.edges[e].length < 1e-4 {
                    next.edges[e].length = 0.005;
                }
                trial = next;
            }
        }
        sweep(&mut trial, b);
        let mut t_score: f64 = b.iter().map(|x| x.score(&trial)).sum();
        polish(&mut trial, b, &mut t_score);
        let mut tb = b.to_vec();
        run_spr_cycle(&mut trial, &mut tb, &mut t_score, &mut rng, 768, 24);
        if t_score.is_finite() && t_score > *score + 1e-4 {
            *tree = trial;
            b.clone_from_slice(&tb);
            *score = t_score;
            // Polish the newly discovered better basin.
            run_spr_cycle(tree, b, score, &mut rng, 1536, 30);
        }
    }
}

fn blocks(a: &Alignment, parts: &[Part], rep: u64) -> Vec<Block> {
    let mut rng = StdRng::seed_from_u64(rep);
    parts
        .iter()
        .map(|p| {
            let mut counts = BTreeMap::new();
            for &idx in &p.sites {
                let j = if rep == 0 {
                    idx
                } else {
                    p.sites[rng.gen_range(0..p.sites.len())]
                };
                *counts
                    .entry(a.rows.iter().map(|r| r[j]).collect())
                    .or_insert(0) += 1;
            }
            Block::new(
                &p.model,
                Patterns {
                    columns: counts.into_iter().collect(),
                    n: a.names.len(),
                },
            )
        })
        .collect()
}

fn start_width(count: usize, threads: usize, bytes: u128) -> usize {
    let budget_bytes = cache_budget_mib(2) as u128 * 1024 * 1024;
    let per_start = bytes.max(1).saturating_mul(2);
    let budget = (budget_bytes / per_start).max(1) as usize;
    count.min(threads).min(budget).max(1)
}

fn optimize_part_rates(t: &mut Tree, blocks: &mut [Block]) {
    if blocks.len() <= 1 {
        return;
    }
    let lengths: Vec<f64> = blocks
        .iter()
        .map(|b| b.data.columns.iter().map(|(_, w)| *w as f64).sum())
        .collect();
    let total_len: f64 = lengths.iter().sum();
    for b in blocks.iter_mut() {
        let cur = b.part_rate;
        let best = maximize(cur, 0.05, 20.0, |r| {
            b.part_rate = r;
            b.score(t)
        });
        b.part_rate = best;
    }
    let mean = blocks
        .iter()
        .zip(&lengths)
        .map(|(b, &l)| b.part_rate * l)
        .sum::<f64>()
        / total_len;
    if mean > 0.0 && mean.is_finite() {
        for b in blocks.iter_mut() {
            b.part_rate /= mean;
        }
        for e in &mut t.edges {
            e.length = (e.length * mean).clamp(1e-7, 10.0);
        }
    }
}

fn search(
    a: &Alignment,
    parts: &[Part],
    args: &Args,
    rep: u64,
) -> Result<(Tree, Vec<Block>, Vec<f64>), String> {
    let mut ensemble = guided::Ensemble::default();
    let mut finalists = Vec::new();
    search_record(a, parts, args, rep, &mut ensemble, &mut finalists)
}

fn search_record(
    a: &Alignment,
    parts: &[Part],
    args: &Args,
    rep: u64,
    ensemble: &mut guided::Ensemble,
    finalists: &mut Vec<(Tree, Vec<Block>, f64)>,
) -> Result<(Tree, Vec<Block>, Vec<f64>), String> {
    let input = blocks(a, parts, rep);
    let user_start = if rep == 0 {
        if let Some(ref tree_path) = args.tree {
            let text = fs::read_to_string(tree_path)
                .map_err(|e| format!("failed to read --tree '{tree_path}': {e}"))?;
            Some(Tree::from_newick(&text, &a.names)?)
        } else {
            None
        }
    } else {
        None
    };
    let joined = Patterns {
        columns: input.iter().flat_map(|b| b.data.columns.clone()).collect(),
        n: a.names.len(),
    };
    let base_tree = user_start.unwrap_or_else(|| joined.start_states(input[0].pi.len()));
    let seed_mix = args.seed.map_or(rep, |s| s ^ rep.rotate_left(13));
    let starts = if args.search == "SPR" && input.iter().all(|block| block.pi.len() == 20) {
        protein_starts(base_tree, args.starts, seed_mix)
    } else if let Some(s) = args.seed {
        base_tree.starts_seeded(args.starts, s ^ rep)
    } else {
        base_tree.starts(args.starts)
    };
    drop(joined);
    // Bound concurrently resident profile arrays. Use the existing Rayon
    // pool for starts and inner loops, never one thread pool per start.
    let width = if args.guided {
        1
    } else if args.search == "SPR" && input.iter().all(|block| block.pi.len() == 20) {
        start_width(
            starts.len(),
            rayon::current_num_threads(),
            cache_bytes(&input),
        )
    } else {
        1
    };
    drop(input);
    let fit = |(index, mut t): (usize, Tree), active: usize| -> Result<_, String> {
        let mut b = blocks(a, parts, rep);
        for block in &mut b {
            block.concurrent_starts = active;
        }
        let mut rng = StdRng::seed_from_u64(42 + index as u64);
        let mut score = f64::NEG_INFINITY;
        for pass in 0..12 {
            let old = score;
            for x in &mut b {
                x.update(&t);
            }
            if args.proportional && b.len() > 1 {
                optimize_part_rates(&mut t, &mut b);
            }
            score = sweep(&mut t, &b);
            if let Some(other) = nni(&t, &b, &mut score) {
                t = other;
            } else if args.search == "SPR" {
                let mut trials = t.spr_band(2, 5, 96, &mut rng);
                let options = SprWorkspace::new(&b).rank(&b, &mut trials);
                for ((other, _), s) in trials.into_iter().zip(options) {
                    if s > score + 1e-8 {
                        t = other;
                        score = s;
                    }
                }
            }
            if pass > 0 && score - old < 1e-6 {
                break;
            }
        }
        sweep(&mut t, &b);
        refine_rates(&mut t, &mut b);
        score = b.iter().map(|x| x.score(&t)).sum();
        if !score.is_finite() {
            return Err("non-finite joint likelihood".into());
        }
        if t.n >= 32 {
            polish(&mut t, &b, &mut score);
        }
        let gappy = gappy_protein(&t, &b);
        if gappy {
            refine_gappy(&mut t, &mut b, &mut score);
        }
        if args.search == "SPR" && (t.n >= 100 || gappy) {
            let previous = score;
            adaptive_spr(&mut t, &b, &mut score);
            if gappy && score > previous {
                polish(&mut t, &b, &mut score);
            }
        }
        if args.search == "SPR" && b.iter().all(|block| block.pi.len() == 20) {
            stochastic_spr(
                &mut t,
                &b,
                &mut score,
                18042 ^ rep.rotate_left(32) ^ index as u64,
            );
            let total_patterns: usize = b.iter().map(|x| x.data.columns.len()).sum();
            if t.n >= 40 && total_patterns <= 400 && (gappy || t.n >= 64) {
                deep_protein_spr(
                    &mut t,
                    &mut b,
                    &mut score,
                    0xD33B_5920 ^ rep.rotate_left(17) ^ index as u64,
                );
            }
            if t.n >= 1000 {
                if let Some((better, value)) = paired_protein(&t, &b, score) {
                    t = better;
                    score = value;
                }
            }
        }
        if args.guided {
            guided::refine(&mut t, &b, &mut score);
        }
        Ok((score, t, b))
    };
    let mut best = None;
    let mut scores = Vec::with_capacity(starts.len());
    let mut high = f64::NEG_INFINITY;
    let mut finalist_keys: Vec<Vec<usize>> = Vec::new();
    let mut jobs = starts.into_iter().enumerate();
    while jobs.len() > 0 {
        let batch: Vec<_> = jobs.by_ref().take(width).collect();
        let active = batch.len();
        let results: Vec<_> = if active == 1 {
            batch.into_iter().map(|job| fit(job, active)).collect()
        } else {
            batch.into_par_iter().map(|job| fit(job, active)).collect()
        };
        // Indexed collection makes exact ties go to the earliest start.
        for result in results {
            let (score, t, b) = result?;
            if args.guided {
                ensemble.record(&t, score, high);
            }
            if rep == 0 && args.starts > 1 {
                let key = topology_key(&t);
                if let Some(pos) = finalist_keys.iter().position(|k| k == &key) {
                    if score > finalists[pos].2 {
                        finalists[pos] = (t.clone(), b.clone(), score);
                    }
                } else {
                    finalist_keys.push(key);
                    finalists.push((t.clone(), b.clone(), score));
                }
            }
            scores.push(score);
            if score > high {
                best = Some((t, b));
                high = score;
            }
        }
        if args.guided && ensemble.converged() {
            break;
        }
    }
    finalists.sort_by(|x, y| y.2.total_cmp(&x.2));
    let (t, b) = best.ok_or("no starting tree")?;
    Ok((t, b, scores))
}

fn parameter_count(taxa: usize, parts: &[Part], proportional: bool) -> usize {
    2 * taxa - 3
        + parts.iter().map(|p| parameters(&p.model)).sum::<usize>()
        + if proportional && parts.len() > 1 {
            parts.len() - 1
        } else {
            0
        }
}

type SearchFit = (Tree, Vec<Block>, Vec<f64>);

fn outer_width(jobs: usize, bytes: u128) -> usize {
    let threads = rayon::current_num_threads();
    let per_job = bytes.max(1);
    let budget = (256 * 1024 * 1024 / per_job).max(1) as usize;
    jobs.min(threads).min(budget).max(1)
}

/// Build a fast NJ+NNI guide tree under a standard baseline model (`LG+G4` or `GTR+G4`).
fn build_guide_tree(a: &Alignment, aa: bool) -> Tree {
    let data = a.patterns(0);
    let mut tree = data.start_states(if aa { 20 } else { 4 });
    let mut base = Block::new(if aa { "LG+G4" } else { "GTR+G4" }, data);
    for pass in 0..3 {
        base.update(&tree);
        let mut score = sweep(&mut tree, std::slice::from_ref(&base));
        if let Some(better) = nni(&tree, std::slice::from_ref(&base), &mut score) {
            tree = better;
        } else if pass > 0 {
            break;
        }
    }
    sweep(&mut tree, std::slice::from_ref(&base));
    tree
}

/// Evaluate a single candidate model on a fixed guide tree topology (optimizing
/// model parameters and branch lengths, like IQ-TREE ModelFinder).
fn eval_on_guide(guide: &Tree, model_name: &str, data: &Patterns) -> Result<f64, String> {
    let mut block = Block::new(model_name, data.clone());
    let mut tree = guide.clone();
    let has_opt_params = block.alpha.is_some()
        || block.freerate.is_some()
        || block.pinv.is_some()
        || block.opt_freqs
        || !block.groups.is_empty();
    let rounds = if has_opt_params { 2 } else { 1 };
    for _ in 0..rounds {
        block.update(&tree);
        sweep(&mut tree, std::slice::from_ref(&block));
    }
    if block.alpha.is_some() && block.pinv.is_some() {
        refine_rates(&mut tree, std::slice::from_mut(&mut block));
    }
    let score = block.score(&tree);
    if !score.is_finite() {
        return Err(format!("non-finite likelihood for {model_name}"));
    }
    Ok(score)
}

fn eval_guide_batch(
    guide: &Tree,
    models: &[String],
    data: &Patterns,
    sample_bytes: u128,
) -> Result<Vec<(String, f64)>, String> {
    let width = outer_width(models.len(), sample_bytes.saturating_mul(2));
    let mut out = Vec::with_capacity(models.len());
    let mut iter = models.iter();
    while iter.len() > 0 {
        let batch: Vec<&String> = iter.by_ref().take(width).collect();
        let results: Vec<Result<(String, f64), String>> = if batch.len() == 1 {
            batch
                .into_iter()
                .map(|m| Ok((m.clone(), eval_on_guide(guide, m, data)?)))
                .collect()
        } else {
            batch
                .into_par_iter()
                .map(|m| Ok((m.clone(), eval_on_guide(guide, m, data)?)))
                .collect()
        };
        for item in results {
            out.push(item?);
        }
    }
    Ok(out)
}

/// Fast two-stage ModelFinder-style selection across all empirical protein matrices
/// (LG, WAG, POISSON, LGWAG, JTT, VT, MTREV, CPREV, Q.PFAM), FreeRate (+R2..+R4),
/// and site-heterogeneous profile mixtures (+C10, +C20), or all 6 DNA models + FreeRate.
fn select_full(
    a: &Alignment,
    parts: &mut [Part],
    aa: bool,
    args: &Args,
    auto: &[(usize, bool, &'static str)],
) -> Result<(String, Option<SearchFit>), String> {
    let partitioned = args.model == "PARTITIONED";
    let guide = build_guide_tree(a, aa);
    let mut report = String::from("selection_basis=guide-tree\nselection_passes=2\n");
    let mut total_fits = 0usize;

    for &(i, _, key) in auto {
        let part_blocks = blocks(a, std::slice::from_ref(&parts[i]), 0);
        let data = &part_blocks[0].data;
        let part_sites = parts[i].sites.len();
        let sample_bytes = cache_bytes(&part_blocks);
        let taxa = a.names.len();

        let stage1: Vec<String> = if aa {
            let mut v = Vec::new();
            for &base in &matrices::AA_ALL {
                v.push(format!("{base}+G4"));
                if base != "LGWAG" {
                    v.push(format!("{base}+F+G4"));
                }
            }
            v
        } else {
            // Stage 1: screen all 12 reversible DNA models under +G4 (and JC69/GTR baseline).
            let mut v: Vec<String> = DNA.iter().map(|base| format!("{base}+G4")).collect();
            v.push("JC69".into());
            v.push("GTR+I+G4".into());
            v
        };

        let mut evaluated = eval_guide_batch(&guide, &stage1, data, sample_bytes)?;

        // Rank stage-1 models by the requested criterion to pick the top-2 base matrices.
        let merit = |model: &str, lnl: f64| -> (Criteria, f64) {
            let k = (2 * taxa - 3) + parameters(model);
            let c = Criteria::from_count(k, part_sites, lnl);
            let v = c.value(key);
            (c, v)
        };
        let mut ranked_s1: Vec<(&str, f64)> = evaluated
            .iter()
            .map(|(m, lnl)| (m.as_str(), merit(m, *lnl).1))
            .collect();
        ranked_s1.sort_by(|x, y| x.1.total_cmp(&y.1));

        let mut top_bases: Vec<(String, bool)> = Vec::new();
        for (m, _) in &ranked_s1 {
            let base = m.split('+').next().unwrap().to_string();
            if !top_bases.iter().any(|(b, _)| b == &base) {
                top_bases.push((base, m.contains("+F")));
                if top_bases.len() == 2 {
                    break;
                }
            }
        }

        let mut seen: HashSet<String> = evaluated.iter().map(|(m, _)| m.clone()).collect();
        let mut stage2: Vec<String> = Vec::new();
        let mut push_unique = |cand: String| {
            if seen.insert(cand.clone()) {
                stage2.push(cand);
            }
        };

        if aa {
            if let Some((b1, f1)) = top_bases.first() {
                let freq = if *f1 { "+F" } else { "" };
                for suffix in [
                    "", "+I", "+I+G4", "+R2", "+R3", "+R4", "+I+R2", "+I+R3", "+I+R4",
                ] {
                    push_unique(format!("{b1}{freq}{suffix}"));
                }
                if *f1 {
                    for suffix in ["+R2", "+R3", "+R4", "+I+R3", "+I+R4"] {
                        push_unique(format!("{b1}{suffix}"));
                    }
                }
                if b1 != "LGWAG" {
                    push_unique(format!("{b1}+FO+G4"));
                    for suffix in ["+C10", "+C10+G4", "+C20", "+C20+G4", "+C10+R3"] {
                        push_unique(format!("{b1}{suffix}"));
                    }
                }
            }
            if let Some((b2, f2)) = top_bases.get(1) {
                let freq = if *f2 { "+F" } else { "" };
                for suffix in ["+I+G4", "+R2", "+R3", "+R4", "+I+R3", "+I+R4"] {
                    push_unique(format!("{b2}{freq}{suffix}"));
                }
                if b2 != "LGWAG" {
                    for suffix in ["+C10+G4", "+C20+G4"] {
                        push_unique(format!("{b2}{suffix}"));
                    }
                } else if let Some(b_single) = ranked_s1
                    .iter()
                    .map(|(m, _)| m.split('+').next().unwrap())
                    .find(|&b| b != "LGWAG" && !top_bases.iter().any(|(tb, _)| tb == b))
                {
                    for suffix in ["+C10+G4", "+C20+G4"] {
                        push_unique(format!("{b_single}{suffix}"));
                    }
                }
            }
        } else {
            for (base, _) in &top_bases {
                for suffix in [
                    "", "+I", "+I+G4", "+R2", "+R3", "+R4", "+I+R2", "+I+R3", "+I+R4",
                ] {
                    push_unique(format!("{base}{suffix}"));
                }
                if matches!(
                    base.as_str(),
                    "F81" | "HKY85" | "K81UF" | "TN93" | "TIM2" | "TIM3" | "TVM" | "GTR"
                ) {
                    push_unique(format!("{base}+FO+G4"));
                }
            }
        }

        let s2_res = eval_guide_batch(&guide, &stage2, data, sample_bytes)?;
        evaluated.extend(s2_res);
        total_fits += evaluated.len();

        let mut winner = None;
        let mut min = f64::INFINITY;
        for (model, lnl) in &evaluated {
            let (c, score_val) = merit(model, *lnl);
            let label = if partitioned {
                format!("{}:{model}", parts[i].name)
            } else {
                model.clone()
            };
            writeln!(
                report,
                "candidate={label}\t{lnl}\t{}\t{}\t{}\t{}",
                c.k,
                c.aic,
                c.aicc.map(|x| x.to_string()).unwrap_or_default(),
                c.bic
            )
            .unwrap();
            if score_val < min {
                min = score_val;
                winner = Some(model.clone());
            }
        }
        let chosen = winner.ok_or_else(|| format!("AICc undefined for {}", parts[i].name))?;
        writeln!(report, "criterion.{}={key}", parts[i].name).unwrap();
        if !partitioned {
            writeln!(report, "criterion={key}").unwrap();
        }
        parts[i].model = chosen;
    }
    writeln!(report, "selection_fits={total_fits}").unwrap();
    Ok((report, None))
}

fn format_site_ranges(sites: &[usize]) -> String {
    if sites.is_empty() {
        return String::new();
    }
    let mut sorted = sites.to_vec();
    sorted.sort_unstable();
    let mut ranges = Vec::new();
    let mut start = sorted[0];
    let mut prev = sorted[0];
    for &s in &sorted[1..] {
        if s == prev + 1 {
            prev = s;
        } else {
            if start == prev {
                ranges.push(format!("{}", start + 1));
            } else {
                ranges.push(format!("{}-{}", start + 1, prev + 1));
            }
            start = s;
            prev = s;
        }
    }
    if start == prev {
        ranges.push(format!("{}", start + 1));
    } else {
        ranges.push(format!("{}-{}", start + 1, prev + 1));
    }
    ranges.join(", ")
}

fn patterns_for_sites(a: &Alignment, sites: &[usize]) -> Patterns {
    let mut counts = BTreeMap::new();
    for &idx in sites {
        *counts
            .entry(a.rows.iter().map(|r| r[idx]).collect())
            .or_insert(0) += 1;
    }
    Patterns {
        columns: counts.into_iter().collect(),
        n: a.names.len(),
    }
}

fn eval_subset_model(
    guide: &Tree,
    model_name: &str,
    data: &Patterns,
    proportional: bool,
) -> Result<f64, String> {
    let mut block = Block::new(model_name, data.clone());
    for _ in 0..2 {
        block.update(guide);
        if proportional {
            let best = maximize(block.part_rate, 0.05, 20.0, |r| {
                block.part_rate = r;
                block.score(guide)
            });
            block.part_rate = best;
        }
    }
    let score = block.score(guide);
    if !score.is_finite() {
        return Err(format!("non-finite likelihood for {model_name}"));
    }
    Ok(score)
}

fn best_model_for_subset(
    guide: &Tree,
    a: &Alignment,
    sites: &[usize],
    explicit_candidates: &[String],
    aa: bool,
    proportional: bool,
    ln_n_total: f64,
) -> Result<(String, f64), String> {
    let data = patterns_for_sites(a, sites);
    let mut models: Vec<String> = Vec::new();
    if !explicit_candidates.is_empty() {
        for m in explicit_candidates {
            if !models.contains(m) {
                models.push(m.clone());
            }
        }
    } else if aa {
        // Two-stage screening: rank all 9 AA bases with +G4, then refine top 2 with rate/freq variants.
        let stage1: Vec<String> = matrices::AA_ALL.iter().map(|b| format!("{b}+G4")).collect();
        let mut s1_scores: Vec<(String, f64)> = Vec::with_capacity(stage1.len());
        for m in &stage1 {
            let ll = eval_subset_model(guide, m, &data, proportional)?;
            let bic = -2.0 * ll + (parameters(m) as f64) * ln_n_total;
            s1_scores.push((m.clone(), bic));
        }
        s1_scores.sort_by(|x, y| x.1.total_cmp(&y.1));
        for (m, _) in s1_scores.iter().take(2) {
            let base = m.split('+').next().unwrap();
            for suffix in ["", "+F", "+G4", "+F+G4", "+I", "+I+G4", "+F+I+G4", "+R3"] {
                let cand = format!("{base}{suffix}");
                if !models.contains(&cand) {
                    models.push(cand);
                }
            }
        }
    } else {
        // Two-stage DNA screening: rank all 6 bases with +G4, then refine top 2 with rate variants.
        let stage1: Vec<String> = DNA.iter().map(|b| format!("{b}+G4")).collect();
        let mut s1_scores: Vec<(String, f64)> = Vec::with_capacity(stage1.len());
        for m in &stage1 {
            let ll = eval_subset_model(guide, m, &data, proportional)?;
            let bic = -2.0 * ll + (parameters(m) as f64) * ln_n_total;
            s1_scores.push((m.clone(), bic));
        }
        s1_scores.sort_by(|x, y| x.1.total_cmp(&y.1));
        for (m, _) in s1_scores.iter().take(2) {
            let base = m.split('+').next().unwrap();
            for suffix in ["", "+I", "+G4", "+I+G4", "+R2", "+R3"] {
                let cand = format!("{base}{suffix}");
                if !models.contains(&cand) {
                    models.push(cand);
                }
            }
        }
    }

    let mut best_model = String::new();
    let mut best_ll = f64::NEG_INFINITY;
    let mut best_bic = f64::INFINITY;
    for m in &models {
        let ll = eval_subset_model(guide, m, &data, proportional)?;
        let bic = -2.0 * ll + (parameters(m) as f64) * ln_n_total;
        if bic < best_bic {
            best_bic = bic;
            best_ll = ll;
            best_model = m.clone();
        }
    }
    Ok((best_model, best_ll))
}

/// PartitionFinder / MFP+MERGE greedy BIC partition merging on a shared guide tree.
fn merge_partitions(
    a: &Alignment,
    parts: &mut Vec<Part>,
    aa: bool,
    args: &Args,
    scheme_path: Option<&str>,
) -> Result<String, String> {
    let initial_count = parts.len();
    let total_sites = a.rows[0].len();
    let ln_n = (total_sites.max(1) as f64).ln();
    let guide = build_guide_tree(a, aa);
    let prop = args.proportional;

    struct Cluster {
        id: usize,
        name: String,
        sites: Vec<usize>,
        is_auto: bool,
        model: String,
        ll: f64,
    }

    struct InitSpec {
        id: usize,
        name: String,
        sites: Vec<usize>,
        is_auto: bool,
        fixed: Vec<String>,
    }
    struct PairJob {
        k0: usize,
        k1: usize,
        sites: Vec<usize>,
        fixed: Vec<String>,
    }

    let mut next_id = 0usize;
    let init_specs: Vec<InitSpec> = parts
        .iter()
        .map(|p| {
            let id = next_id;
            next_id += 1;
            let is_auto = auto_criterion(&p.model).is_some();
            let fixed = if is_auto {
                vec![]
            } else {
                vec![p.model.clone()]
            };
            InitSpec {
                id,
                name: p.name.clone(),
                sites: p.sites.clone(),
                is_auto,
                fixed,
            }
        })
        .collect();

    let eval_cluster = |spec: InitSpec| -> Result<Cluster, String> {
        let (model, ll) =
            best_model_for_subset(&guide, a, &spec.sites, &spec.fixed, aa, prop, ln_n)?;
        Ok(Cluster {
            id: spec.id,
            name: spec.name,
            sites: spec.sites,
            is_auto: spec.is_auto,
            model,
            ll,
        })
    };

    let mut clusters: Vec<Cluster> = if init_specs.len() > 1 && rayon::current_num_threads() > 1 {
        init_specs
            .into_par_iter()
            .map(eval_cluster)
            .collect::<Result<Vec<_>, _>>()?
    } else {
        init_specs
            .into_iter()
            .map(eval_cluster)
            .collect::<Result<Vec<_>, _>>()?
    };

    let scheme_bic = |cs: &[Cluster]| -> f64 {
        let ll_sum: f64 = cs.iter().map(|c| c.ll).sum();
        let k = (2 * a.names.len() - 3)
            + cs.iter().map(|c| parameters(&c.model)).sum::<usize>()
            + if prop && cs.len() > 1 {
                cs.len() - 1
            } else {
                0
            };
        -2.0 * ll_sum + (k as f64) * ln_n
    };

    let initial_bic = scheme_bic(&clusters);
    let mut current_bic = initial_bic;
    let mut pair_cache: BTreeMap<(usize, usize), (String, f64)> = BTreeMap::new();
    let mut report = format!(
        "partition_merge=greedy-bic\ninitial_partitions={initial_count}\nmerge_bic_before={initial_bic:.6}\n"
    );

    let prop_penalty = if prop { 1.0 } else { 0.0 };
    while clusters.len() > 1 {
        let mut to_eval: Vec<PairJob> = Vec::new();
        for i in 0..clusters.len() {
            for j in (i + 1)..clusters.len() {
                let key = (
                    clusters[i].id.min(clusters[j].id),
                    clusters[i].id.max(clusters[j].id),
                );
                if !pair_cache.contains_key(&key) {
                    let mut merged_sites = clusters[i].sites.clone();
                    merged_sites.extend_from_slice(&clusters[j].sites);
                    merged_sites.sort_unstable();
                    let fixed = if clusters[i].is_auto || clusters[j].is_auto {
                        vec![]
                    } else if clusters[i].model == clusters[j].model {
                        vec![clusters[i].model.clone()]
                    } else {
                        vec![clusters[i].model.clone(), clusters[j].model.clone()]
                    };
                    to_eval.push(PairJob {
                        k0: key.0,
                        k1: key.1,
                        sites: merged_sites,
                        fixed,
                    });
                }
            }
        }
        type PairResult = ((usize, usize), (String, f64));
        let eval_job = |job: PairJob| -> Result<PairResult, String> {
            let res = best_model_for_subset(&guide, a, &job.sites, &job.fixed, aa, prop, ln_n)?;
            Ok(((job.k0, job.k1), res))
        };
        let computed = if to_eval.len() > 1 && rayon::current_num_threads() > 1 {
            to_eval
                .into_par_iter()
                .map(eval_job)
                .collect::<Result<Vec<_>, _>>()?
        } else {
            to_eval
                .into_iter()
                .map(eval_job)
                .collect::<Result<Vec<_>, _>>()?
        };
        for (key, val) in computed {
            pair_cache.insert(key, val);
        }

        let mut best_pair: Option<(usize, usize, f64, String, f64)> = None;
        for i in 0..clusters.len() {
            for j in (i + 1)..clusters.len() {
                let key = (
                    clusters[i].id.min(clusters[j].id),
                    clusters[i].id.max(clusters[j].id),
                );
                let (m_ij, ll_ij) = &pair_cache[&key];
                let dp = (parameters(m_ij) as f64)
                    - (parameters(&clusters[i].model) as f64)
                    - (parameters(&clusters[j].model) as f64)
                    - prop_penalty;
                let delta_bic = -2.0 * (*ll_ij - clusters[i].ll - clusters[j].ll) + dp * ln_n;
                if delta_bic < -1e-6 && best_pair.as_ref().is_none_or(|b| delta_bic < b.2) {
                    best_pair = Some((i, j, delta_bic, m_ij.clone(), *ll_ij));
                }
            }
        }
        let Some((i, j, delta_bic, m_ij, ll_ij)) = best_pair else {
            break;
        };
        let right = clusters.remove(j);
        let left = clusters.remove(i);
        let mut sites = left.sites;
        sites.extend(right.sites);
        sites.sort_unstable();
        let name = format!("{}+{}", left.name, right.name);
        writeln!(
            report,
            "merge_step={}+{}->{name}\t{m_ij}\tdeltaBIC={delta_bic:.4}",
            left.name, right.name
        )
        .unwrap();
        let id = next_id;
        next_id += 1;
        clusters.push(Cluster {
            id,
            name,
            sites,
            is_auto: left.is_auto || right.is_auto,
            model: m_ij,
            ll: ll_ij,
        });
        current_bic = scheme_bic(&clusters);
    }

    writeln!(
        report,
        "merged_partitions={}\nmerge_bic_after={current_bic:.6}",
        clusters.len()
    )
    .unwrap();

    *parts = clusters
        .into_iter()
        .map(|c| Part {
            name: c.name,
            sites: c.sites,
            model: c.model,
        })
        .collect();

    if let Some(path) = scheme_path {
        let mut txt = String::new();
        for p in parts.iter() {
            writeln!(
                txt,
                "{}, {} = {}",
                p.model,
                p.name,
                format_site_ranges(&p.sites)
            )
            .unwrap();
        }
        fs::write(path, txt).map_err(|e| format!("failed to write {path}: {e}"))?;
        writeln!(report, "best_scheme={path}").unwrap();
    }
    Ok(report)
}

// Refit the entire linked tree for each distinct model vector. Retain only
// scores across sweeps plus the single current winning fit, so memory does
// not grow by a tree per candidate while avoiding a redundant final search.
fn select(
    a: &Alignment,
    parts: &mut [Part],
    aa: bool,
    args: &Args,
) -> Result<(String, Option<SearchFit>), String> {
    let partitioned = args.model == "PARTITIONED";
    let mut auto = Vec::new();
    for (i, p) in parts.iter_mut().enumerate() {
        if let Some((is_full, key)) = auto_criterion(&p.model) {
            auto.push((i, is_full, key));
            p.model = if aa { "LG" } else { "JC69" }.into();
        }
    }
    if auto.is_empty() {
        return Ok((String::new(), None));
    }
    if auto.iter().any(|&(_, is_full, _)| is_full) {
        return select_full(a, parts, aa, args, &auto);
    }
    let sample_bytes = cache_bytes(&blocks(a, parts, 0));
    let mut cache = BTreeMap::new();
    let mut best_fit: Option<(Vec<String>, SearchFit)> = None;
    let models = candidates(aa);
    for pass in 1..=8 {
        let mut report = format!("selection_basis=full-search\nselection_passes={pass}\n");
        let mut changed = false;
        for &(i, _, key) in &auto {
            let mut pending = Vec::new();
            for (idx, model) in models.iter().enumerate() {
                let mut trial = parts.to_vec();
                trial[i].model.clone_from(model);
                let names: Vec<_> = trial.iter().map(|p| p.model.clone()).collect();
                if !cache.contains_key(&names) {
                    pending.push((idx, trial, names));
                }
            }
            let mut computed: Vec<Option<SearchFit>> = (0..models.len()).map(|_| None).collect();
            let width = outer_width(pending.len(), sample_bytes.saturating_mul(4));
            let mut jobs = pending.into_iter();
            while jobs.len() > 0 {
                let batch: Vec<_> = jobs.by_ref().take(width).collect();
                let results: Vec<Result<_, String>> = if batch.len() == 1 {
                    batch
                        .into_iter()
                        .map(|(idx, trial, names)| Ok((idx, names, search(a, &trial, args, 0)?)))
                        .collect()
                } else {
                    batch
                        .into_par_iter()
                        .map(|(idx, trial, names)| Ok((idx, names, search(a, &trial, args, 0)?)))
                        .collect()
                };
                for item in results {
                    let (idx, names, fit) = item?;
                    let v = fit.2.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                    cache.insert(names, v);
                    computed[idx] = Some(fit);
                }
            }
            let mut winner = None;
            let mut winner_fit = None;
            let mut min = f64::INFINITY;
            for (idx, model) in models.iter().enumerate() {
                let mut trial = parts.to_vec();
                trial[i].model.clone_from(model);
                let names: Vec<_> = trial.iter().map(|p| p.model.clone()).collect();
                let value = cache[&names];
                let fit = computed[idx].take();
                let c = Criteria::from_count(
                    parameter_count(a.names.len(), &trial, args.proportional),
                    a.rows[0].len(),
                    value,
                );
                let label = if partitioned {
                    format!("{}:{model}", parts[i].name)
                } else {
                    model.clone()
                };
                writeln!(
                    report,
                    "candidate={label}\t{value}\t{}\t{}\t{}\t{}",
                    c.k,
                    c.aic,
                    c.aicc.map(|x| x.to_string()).unwrap_or_default(),
                    c.bic
                )
                .unwrap();
                if c.value(key) < min {
                    min = c.value(key);
                    winner = Some(model);
                    winner_fit = fit.map(|f| (names, f));
                }
            }
            let p = &mut parts[i];
            let name = winner.ok_or_else(|| format!("AICc undefined for {}", p.name))?;
            writeln!(report, "criterion.{}={key}", p.name).unwrap();
            if !partitioned {
                writeln!(report, "criterion={key}").unwrap();
            }
            if let Some(fit) = winner_fit {
                best_fit = Some(fit);
            }
            changed |= p.model != *name;
            p.model.clone_from(name);
        }
        if !changed || auto.len() == 1 {
            writeln!(report, "selection_fits={}", cache.len()).unwrap();
            let final_models: Vec<_> = parts.iter().map(|p| p.model.clone()).collect();
            let reused = best_fit
                .filter(|(names, _)| *names == final_models)
                .map(|(_, fit)| fit);
            return Ok((report, reused));
        }
    }
    Err("AUTO partitions did not stabilize after 8 passes; specify fixed models".into())
}

pub fn run(args: &Args, now: Instant) -> Result<(), Box<dyn std::error::Error>> {
    let spec = match (&args.partitions, args.model.as_str()) {
        (Some(path), "PARTITIONED") => Some(fs::read_to_string(path)?),
        (None, "PARTITIONED") => return Err("missing --partitions file".into()),
        (Some(_), _) => return Err("use --model PARTITIONED".into()),
        _ => None,
    };
    let aa = if let Some(text) = &spec {
        let explicit = text
            .trim_start_matches('\u{feff}')
            .lines()
            .map(|l| l.split('#').next().unwrap().trim())
            .filter(|l| !l.is_empty())
            .map(|l| l.split(',').next().unwrap().trim().to_uppercase())
            .find(|m| !m.starts_with("AUTO-"));
        match explicit {
            Some(model) => protein(&model),
            None => {
                args.datatype
                    .as_deref()
                    .ok_or("specify --datatype aa or nt for all-AUTO partitions")?
                    == "aa"
            }
        }
    } else if args.model.starts_with("AUTO-") {
        args.datatype.as_deref() == Some("aa")
    } else {
        protein(&args.model)
    };
    let alphabet = if aa { "aa" } else { "nt" };
    if args.datatype.as_deref().is_some_and(|x| x != alphabet) {
        return Err("datatype and model mismatch".into());
    }
    let a = Alignment::read(&fs::read_to_string(&args.input)?, aa)?;
    let len = a.rows[0].len();
    let mut parts = if let Some(text) = spec {
        parse(&text, len)?
    } else {
        vec![Part {
            name: "all".into(),
            sites: (0..len).collect(),
            model: args.model.clone(),
        }]
    };
    let data = a.patterns(0);
    if args.nj_only {
        println!(
            "{}",
            data.start_states(if aa { 20 } else { 4 })
                .newick(&a.names, &Supports::new(), 0)
        );
        return Ok(());
    }
    let partitioned = args.model == "PARTITIONED";
    let initial_parts = parts.clone();
    if args.gcf && initial_parts.len() < 2 {
        return Err("--gcf requires at least 2 partitions".into());
    }
    let (report, reused) = if partitioned && args.merge_partitions {
        let scheme_path = format!("{}.phyrust.best_scheme.txt", args.input);
        (
            merge_partitions(&a, &mut parts, aa, args, Some(&scheme_path))?,
            None,
        )
    } else {
        select(&a, &mut parts, aa, args)?
    };
    let mut ensemble = guided::Ensemble::default();
    let mut finalists = Vec::new();
    let fast_single_dna = !aa
        && !partitioned
        && !parts[0].model.contains("+R")
        && args.starts == 1
        && args.tree.is_none()
        && !args.evaluate
        && reused.is_none();
    let (mut tree, b, scores) = if args.evaluate {
        let tree_path = args.tree.as_deref().ok_or("--evaluate requires --tree")?;
        let text = fs::read_to_string(tree_path)
            .map_err(|e| format!("failed to read --tree '{tree_path}': {e}"))?;
        let mut t = Tree::from_newick(&text, &a.names)?;
        let mut blk = blocks(&a, &parts, 0);
        let mut prev = f64::NEG_INFINITY;
        for _ in 0..8 {
            sweep(&mut t, &blk);
            for x in blk.iter_mut() {
                x.update(&t);
            }
            if args.proportional && blk.len() > 1 {
                optimize_part_rates(&mut t, &mut blk);
            }
            let cur: f64 = blk.iter().map(|x| x.score(&t)).sum();
            if cur.is_finite() && (cur - prev).abs() < 1e-6 {
                break;
            }
            prev = cur;
        }
        sweep(&mut t, &blk);
        refine_rates(&mut t, &mut blk);
        let final_s: f64 = blk.iter().map(|x| x.score(&t)).sum();
        if !final_s.is_finite() {
            return Err("non-finite likelihood on fixed --tree".into());
        }
        (t, blk, vec![final_s])
    } else if let Some(fit) =
        reused.filter(|_| !args.guided && args.starts == 1 && args.tree.is_none())
    {
        fit
    } else if fast_single_dna {
        let (t, m, score, sc) = if let Some(seed) = args.seed {
            crate::ml::search_seeded(
                &data,
                &parts[0].model,
                args.starts,
                args.search == "SPR",
                seed,
            )
        } else {
            crate::ml::search(&data, &parts[0].model, args.starts, args.search == "SPR")
        };
        if !score.is_finite() {
            return Err("non-finite likelihood".into());
        }
        let blk = Block::from_dna_model(&parts[0].model, data.clone(), &m);
        (t, vec![blk], sc)
    } else {
        search_record(&a, &parts, args, 0, &mut ensemble, &mut finalists)?
    };
    let mut support_counts = Supports::new();
    let mut boot_trees = Vec::new();
    let mut trees = String::new();
    let mut ufb_meta: Option<(usize, usize, f64)> = None;
    let mut effective_bootstrap = args.bootstrap;
    let need_boot = args.bootstrap > 0 && matches!(args.support.as_str(), "bootstrap" | "tbe");
    if need_boot {
        let boot_width = outer_width(args.bootstrap, cache_bytes(&b));
        let mut reps = 1..(args.bootstrap + 1);
        while !reps.is_empty() {
            let batch: Vec<_> = reps.by_ref().take(boot_width).collect();
            let done: Vec<Result<_, String>> = if batch.len() == 1 {
                batch
                    .into_iter()
                    .map(|r| {
                        let (t, _, _) = search(&a, &parts, args, r as u64)?;
                        Ok((t.newick(&a.names, &Supports::new(), 0), t))
                    })
                    .collect()
            } else {
                batch
                    .into_par_iter()
                    .map(|r| {
                        let (t, _, _) = search(&a, &parts, args, r as u64)?;
                        Ok((t.newick(&a.names, &Supports::new(), 0), t))
                    })
                    .collect()
            };
            for item in done {
                let (nwk, t) = item?;
                writeln!(trees, "{nwk}")?;
                if args.support == "tbe" {
                    boot_trees.push(t);
                } else {
                    for s in t.splits() {
                        *support_counts.entry(s).or_default() += 1;
                    }
                }
            }
        }
    }
    let tree_newick = match args.support.as_str() {
        "ufb" | "sh-alrt+ufb" => {
            let ufb_reps = if args.bootstrap > 0 {
                args.bootstrap
            } else {
                1000
            };
            effective_bootstrap = ufb_reps;
            let ufb = support::ufboot(&tree, &b, &finalists, ufb_reps, args.seed);
            if !args.evaluate {
                tree = ufb.tree;
            }
            for bt in &ufb.boot_trees {
                writeln!(trees, "{}", bt.newick(&a.names, &Supports::new(), 0))?;
            }
            ufb_meta = Some((ufb.pool_size, ufb.rounds, ufb.corr));
            if args.support == "sh-alrt+ufb" {
                let sh = support::sh_alrt(&tree, &b, 1000);
                let labels: BTreeMap<_, _> = tree
                    .splits()
                    .into_iter()
                    .map(|s| {
                        let sh_v = sh.get(&s).copied().unwrap_or(0.0);
                        let u_v = ufb.support.get(&s).copied().unwrap_or(0.0);
                        (s, format!("{sh_v:.1}/{u_v:.1}"))
                    })
                    .collect();
                tree.newick_labeled(&a.names, &labels)
            } else {
                let labels: BTreeMap<_, _> = ufb
                    .support
                    .into_iter()
                    .map(|(s, v)| (s, format!("{v:.1}")))
                    .collect();
                tree.newick_labeled(&a.names, &labels)
            }
        }
        "tbe" => {
            let labels: BTreeMap<_, _> = support::tbe(&tree, &boot_trees)
                .into_iter()
                .map(|(s, v)| (s, format!("{v:.2}")))
                .collect();
            tree.newick_labeled(&a.names, &labels)
        }
        "abayes" => {
            let labels: BTreeMap<_, _> = support::abayes(&tree, &b)
                .into_iter()
                .map(|(s, v)| (s, format!("{v:.3}")))
                .collect();
            tree.newick_labeled(&a.names, &labels)
        }
        "sh-alrt" => {
            let labels: BTreeMap<_, _> = support::sh_alrt(&tree, &b, 1000)
                .into_iter()
                .map(|(s, v)| (s, format!("{v:.1}")))
                .collect();
            tree.newick_labeled(&a.names, &labels)
        }
        "none" => tree.newick(&a.names, &Supports::new(), 0),
        _ => tree.newick(&a.names, &support_counts, args.bootstrap),
    };
    let total: f64 = b.iter().map(|x| x.score(&tree)).sum();
    let chosen = if partitioned {
        &args.model
    } else {
        &parts[0].model
    };
    let mut stats = format!(
        "model={}\ndatatype={alphabet}\ntaxa={}\nlnL={total:.10}\nbootstrap={}\nsupport_method={}\nsearch={}\nstarts={}\nstart_lnL={scores:?}\ntime={:.3} seconds\n",
        chosen,
        tree.n,
        effective_bootstrap,
        args.support,
        args.search,
        scores.len(),
        now.elapsed().as_secs_f64()
    );
    if let Some((pool_size, rounds, corr)) = ufb_meta {
        writeln!(
            stats,
            "ufboot_trees={pool_size}\nufboot_rounds={rounds}\nufboot_corr={corr:.4}"
        )?;
    }
    if let Some(seed) = args.seed {
        writeln!(stats, "seed={seed}")?;
    }
    if args.evaluate {
        writeln!(stats, "evaluated_tree=true")?;
    }
    stats.push_str(&report);
    let k = parameter_count(tree.n, &parts, args.proportional);
    let criteria = Criteria::from_count(k, len, total);
    writeln!(stats, "k={k}\nAIC={}\nBIC={}", criteria.aic, criteria.bic)?;
    if let Some(v) = criteria.aicc {
        writeln!(stats, "AICc={v}")?;
    }
    for (p, x) in parts.iter().zip(&b) {
        let suffix = if partitioned {
            format!(".{}", p.name)
        } else {
            String::new()
        };
        if let Some(v) = x.alpha {
            writeln!(stats, "gamma{suffix}={v}")?;
        }
        if let Some(ref cats) = x.freerate {
            let desc: Vec<String> = cats.iter().map(|(r, w)| format!("{w:.5}:{r:.5}")).collect();
            writeln!(stats, "freerate{suffix}={}", desc.join(","))?;
        }
        if let Some(v) = x.pinv {
            writeln!(stats, "pinv{suffix}={v}")?;
        }
        if args.proportional && partitioned {
            writeln!(stats, "partition_rate.{}={:.6}", p.name, x.part_rate)?;
        }
        if let Some(mix) = x.mixture {
            if x.opt_weights {
                writeln!(stats, "mixture{suffix}={mix}+W")?;
                let ws: Vec<String> = x.kernels.iter().map(|&(_, w)| format!("{w:.5}")).collect();
                writeln!(stats, "mixture_weights{suffix}=[{}]", ws.join(","))?;
            } else {
                writeln!(stats, "mixture{suffix}={mix}")?;
            }
        }
        if aa || x.opt_freqs {
            writeln!(stats, "frequencies{suffix}={:?}", x.pi)?;
        }

        writeln!(
            stats,
            "partition.{}={}\t{}\t{:.10}",
            p.name,
            p.model,
            p.sites.len(),
            x.score(&tree)
        )?;
        if !aa {
            writeln!(stats, "parameters.{}={:?}\t{:?}", p.name, x.pi, x.rates)?;
        }
    }
    let prefix = format!("{}.phyrust", args.input);
    if args.guided {
        ensemble.write(&prefix, &a.names, &mut stats, args.starts)?;
    }
    if let Some(ref test_path) = args.test_trees {
        let text = fs::read_to_string(test_path)
            .map_err(|e| format!("failed to read --test-trees '{test_path}': {e}"))?;
        let user_trees = Tree::parse_newick_set(&text, &a.names)?;
        if user_trees.len() < 2 {
            return Err("--test-trees requires at least 2 Newick trees".into());
        }
        let fit_one = |mut t: Tree| -> (Tree, Vec<Block>, f64) {
            sweep(&mut t, &b);
            let s: f64 = b.iter().map(|x| x.score(&t)).sum();
            (t, b.clone(), s)
        };
        let evaluated: Vec<(Tree, Vec<Block>, f64)> = if rayon::current_num_threads() > 1 {
            user_trees.into_par_iter().map(fit_one).collect()
        } else {
            user_trees.into_iter().map(fit_one).collect()
        };
        writeln!(stats, "tested_trees={}", evaluated.len())?;
        diagnostics::write_topology_tests(&format!("{prefix}.tests.tsv"), &evaluated, 10_000)?;
    } else if finalists.len() >= 2 {
        diagnostics::write_topology_tests(&format!("{prefix}.tests.tsv"), &finalists, 10_000)?;
    }
    if !trees.is_empty() {
        fs::write(format!("{prefix}.boot"), trees)?;
    }
    if args.asr {
        let n_nodes = diagnostics::write_asr(&prefix, &a, &parts, &b, &tree, aa)?;
        writeln!(
            stats,
            "asr_nodes={n_nodes}\nasr_state={prefix}.state\nasr_fasta={prefix}.asr.fa\nasr_tree={prefix}.asr.treefile"
        )?;
    }
    if !args.no_signals {
        let scfl_map = if args.scfl && b.len() == 1 {
            Some(diagnostics::scf_likelihood(&tree, &b[0]))
        } else {
            None
        };
        let gcf_map = if args.gcf && partitioned {
            let loci_path = format!("{prefix}.loci.treefile");
            let (map, n_loci) =
                diagnostics::fit_locus_trees_and_gcf(&a, &initial_parts, &tree, aa, &loci_path)?;
            writeln!(stats, "gcf_loci={n_loci}\nloci_trees={loci_path}")?;
            Some(map)
        } else {
            None
        };
        crate::signal::write_with_factors(
            &format!("{prefix}.signals.tsv"),
            &tree,
            &data,
            &a.names,
            scfl_map.as_ref(),
            gcf_map.as_ref(),
        )?;
        let failed = diagnostics::write_composition(
            &format!("{prefix}.composition.tsv"),
            &a,
            if aa { 20 } else { 4 },
        )?;
        writeln!(stats, "composition_failed={failed}")?;
    }
    fs::write(format!("{prefix}.stats"), &stats)?;
    fs::write(format!("{prefix}.treefile"), tree_newick)?;
    print!("{stats}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn joint_rollback_and_variable_rate_scaling() {
        let data = Alignment::parse(">a\nACGT\n>b\nACGA\n>c\nTCGT\n>d\nGCTA").unwrap();
        let mut tree = data.patterns(0).start();
        for edge in &mut tree.edges {
            edge.length = 0.1;
        }
        let (same, a, p, score) =
            crate::ml::joint_rates(&tree, 0.8, 0.3, -1., true, |_, _, _| f64::NAN);
        assert_eq!((a, p, score), (0.8, 0.3, -1.));
        assert!(same.edges.iter().all(|e| e.length == 0.1));
        let mut scaled = false;
        let (_, a, p, score) =
            crate::ml::joint_rates(&tree, 0.8, 0.3, -0.2, true, |trial, x, y| {
                if trial.edges[0].length != 0.1 {
                    scaled = true;
                    assert!((trial.edges[0].length / (1. - y) - 0.1 / 0.7).abs() < 1e-12);
                }
                -(x - 1.2).powi(2) - (y - 0.5).powi(2)
            });
        assert!(scaled && score > -0.001 && a > 1. && p > 0.4);
    }

    #[test]
    fn streamed_nni_matches_materialized_moves() {
        let data = Alignment::read(
            ">a\nARNDBX\n>b\nVRNDBZ\n>c\nGYNDZA\n>d\nYYNDCQ\n>e\nCYNDGE\n>f\nARNDXX",
            true,
        )
        .unwrap();
        let b = [Block::new("LG+I+G4", data.patterns(0))];
        let t = b[0].data.start_states(20);
        let mut best = f64::NEG_INFINITY;
        let mut expected = t.clone();
        for (mut trial, e) in t.neighbors() {
            let score = optimize(&mut trial, &b, e, &mut [vec![]]);
            if score > best + 1e-8 {
                best = score;
                expected = trial;
            }
        }
        for workers in [1, 4] {
            rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap()
                .install(|| {
                    let mut score = f64::NEG_INFINITY;
                    let found = nni(&t, &b, &mut score).unwrap();
                    assert_eq!(score, best);
                    for (x, y) in found.edges.iter().zip(&expected.edges) {
                        assert_eq!((x.ends, x.length), (y.ends, y.length));
                    }
                });
        }
    }

    #[test]
    fn linked_refinement_preserves_joint_likelihood() {
        let a = Alignment::parse(">a\nAACAAAACAC\n>b\nAACGACAACC\n>c\nGACGGAACTC\n>d\nGACTTAACCC")
            .unwrap();
        let parts = parse("JC69+I+G4, one=1-5\nHKY85+I+G4, two=6-10", 10).unwrap();
        let mut b = blocks(&a, &parts, 0);
        let mut tree = a.patterns(0).start_states(4);
        let old: f64 = b.iter().map(|x| x.score(&tree)).sum();
        refine_rates(&mut tree, &mut b);
        assert!(b.iter().map(|x| x.score(&tree)).sum::<f64>() >= old);
    }

    #[test]
    fn cached_passes_match_fresh_pruning() {
        for (aa, model, text) in [
            (true,"WAG+F+I+G4",">a\nARNDBX-?J\n>b\nVRNDBZ-XJ\n>c\nGYNDZA-?A\n>d\nYYNDCQ-?V\n>e\nCYNDGE-XJ\n>f\nARNDXX-?L"),
            (false,"GTR+I+G4",">a\nACGTNN-?\n>b\nACGRYM-N\n>c\nACGTAT-?\n>d\nTCGCGT-?\n>e\nGCGTAA-?\n>f\nACAGAC-?"),
        ] {
            let a=Alignment::read(text,aa).unwrap();
            let b=Block::new(model,a.patterns(0));
            let mut t=b.data.start_states(b.pi.len());
            let mut caches=cache(std::slice::from_ref(&b),1);
            assert_eq!(caches[0].len(),4);
            assert!(cache(std::slice::from_ref(&b),usize::MAX)[0].is_empty());
            let mut check=|tree:&Tree,e:usize|{
                let cached=b.terms(tree,e,&mut caches[0]);
                let fresh=b.terms(tree,e,&mut []);
                for length in [1e-7,0.12,10.] {
                    assert_eq!(b.eval(&cached,length),b.eval(&fresh,length));
                }
            };
            for e in 0..t.edges.len() {
                check(&t,e);
                t.edges[e].length=if e%2==0 {1e-7} else {9.9};
                check(&t,(e+1)%t.edges.len());
            }
            let mut rng=StdRng::seed_from_u64(42);
            for (tree,e) in t.neighbors().into_iter().chain(t.spr_band(2,5,96,&mut rng)) {
                check(&tree,e);
            }
            let mut scales=vec![0.;b.data.columns.len()];
            let mut pruning=Pruning{block:&b,kernel:b.primary_kernel(),tree:&t,links:&adjacency(&t),rate:1.2,scale:&mut scales};
            for tip in 0..t.n {
                let full=pruning.plain(tip,t.n);
                let dense=pruning.project(tip,0.5,Some(&full));
                assert!((dense-pruning.project(tip,0.5,None)).amax()<1e-14);
            }
        }
    }

    #[test]
    fn rates_and_frequency_counts() {
        assert_eq!(parameters("LG+F+I+G4"), 21);
        assert_eq!(parameters("TN93+I+G4"), 7);
        assert_eq!(canonical("LG+G4+I+F").unwrap(), "LG+F+I+G4");
        assert_eq!(canonical("K80+F+G4").unwrap(), "HKY85+G4");
        assert!(canonical("LG+I+I").is_err());
        let a = Alignment::read(">a\nAAAA\n>b\nARND\n>c\nABZX\n>d\nAAAR", true).unwrap();
        let b = Block::new("LG+F+I+G4", a.patterns(0));
        assert!((b.pi[0] - 9. / 13.).abs() < 1e-5);
        assert!(b.invariant.iter().any(|x| (*x - b.pi[0]).abs() < 1e-12));
        assert_eq!(b.invariant.iter().filter(|x| **x == 0.).count(), 3);
    }
    #[test]
    fn rejects_bad_maps() {
        for text in [
            "",
            "JC69,a=0-6",
            "JC69,a=1-7",
            "JC69,a=1-4",
            "JC69,a=1-4\nF81,b=4-6",
            "LG,a=1-3\nJC69,b=4-6",
            "LG,a=1-3\nWAG,a=4-6",
            "LG,a=1-6\\0",
            "AUTO-XYZ,a=1-6",
        ] {
            assert!(parse(text, 6).is_err(), "{text}");
        }
    }
    #[test]
    fn stratified_replicates_keep_sizes() {
        let parts = parse("JC69, a = 1-9\\3, 2-9\\3\nF81,b=3-9\\3", 9).unwrap();
        let a = Alignment::parse(">a\nAACAA C AAC\n>b\nAACAA CAAC\n>c\nAACAA CAAC\n>d\nAACAA CAAC")
            .unwrap();
        for r in 0..10 {
            let bs = blocks(&a, &parts, r);
            assert_eq!(bs[0].data.columns, vec![(vec![1; 4], 6)]);
            assert_eq!(bs[1].data.columns, vec![(vec![2; 4], 3)]);
        }
    }
    #[test]
    fn protein_states_and_matrix_normalization() {
        let a=Alignment::read(">a\nARNDCQEGHILKMFPSTWYV\n>b\nARNDCQEGHILKMFPSTWYV\n>c\nARNDCQEGHILKMFPSTWYV\n>d\nBZJX-?EGHILKMFPSTWYV",true).unwrap();
        assert_eq!(a.rows[0], (0..20).map(|i| 1 << i).collect::<Vec<_>>());
        assert_eq!(a.rows[3][..4], [12, 96, 1536, (1 << 20) - 1]);
        for name in ["LG", "WAG", "POISSON"] {
            let b = Block::new(name, a.patterns(0));
            let p = b.primary_kernel().projection(0.2);
            let pi = b.primary_kernel().root.map(|x| x * x);
            assert!((pi.sum() - 1.).abs() < 1e-12);
            let q = b.primary_kernel().projection(1e-7);
            assert!(((1. - pi.dot(&q.diagonal())) / 1e-7 - 1.).abs() < 1e-5);
            for i in 0..20 {
                assert!((p.row(i).sum() - 1.).abs() < 1e-12);
                for j in 0..20 {
                    assert!((pi[i] * p[(i, j)] - pi[j] * p[(j, i)]).abs() < 1e-12);
                }
            }
            if name == "POISSON" {
                assert!((p[(0, 1)] - (1. - (-0.2_f64 * 20. / 19.).exp()) / 20.).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn cumulative_scales_survive_reroots_and_moves() {
    let n = 256;
    let mut rng = StdRng::seed_from_u64(13);
    let columns = (0..17)
        .map(|j| {
            let masks = (0..n)
                .map(|i| {
                    if j == 0 {
                        1
                    } else if i % 31 == 0 {
                        (1 << 20) - 1
                    } else {
                        1 << rng.gen_range(0..20)
                    }
                })
                .collect();
            (masks, j % 3 + 1)
        })
        .collect();
    let b = Block::new("LG+I+G4", Patterns { columns, n });
    let mut tree = b.data.start_states(20);
    let mut caches = cache(std::slice::from_ref(&b), 1);
    let mut check = |t: &Tree, e: usize| {
        let x = t.edges[e].length;
        let fast = b.eval(&b.terms(t, e, &mut caches[0]), x);
        let reference = b.eval(&b.terms(t, e, &mut []), x);
        assert!((fast - reference).abs() < 1e-6, "{fast} {reference}");
    };
    for edge in [0, 203, 15, 330, 1] {
        check(&tree, edge);
        tree.edges[edge].length = 0.217;
    }
    for (trial, e) in tree.spr_band(2, 5, 4, &mut rng) {
        check(&trial, e);
    }
    for (trial, e) in tree.neighbors().into_iter().take(4) {
        check(&trial, e);
    }
}

#[test]
fn parallel_gamma_preserves_category_order_and_cached_sweeps() {
    for model in ["LG+G4", "WAG+I+G4"] {
        let n = 8;
        let mut rng = StdRng::seed_from_u64(14);
        let columns = (0..300)
            .map(|_| ((0..n).map(|_| 1 << rng.gen_range(0..20)).collect(), 1))
            .collect();
        let b = Block::new(model, Patterns { columns, n });
        let run = |threads| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    let mut tree = b.data.start_states(20);
                    let before = b.score(&tree);
                    let cached = sweep(&mut tree, std::slice::from_ref(&b));
                    let fresh = b.score(&tree);
                    assert!(before.is_finite() && (cached - fresh).abs() < 1e-8);
                    (before, cached, fresh)
                })
        };
        assert_eq!(run(1), run(4));
    }
}

#[test]
fn sparse_gamma_reuses_only_independent_checkpoints() {
    let n = 257;
    let mut rng = StdRng::seed_from_u64(1500);
    for (model, alpha) in [("WAG+G4", 0.15), ("LG+G4", 3.0)] {
        let columns = (0..21)
            .map(|j| {
                let masks = (0..n)
                    .map(|i| {
                        if (i + j) % 37 == 0 {
                            (1 << 20) - 1
                        } else {
                            1 << rng.gen_range(0..20)
                        }
                    })
                    .collect();
                (masks, j % 4 + 1)
            })
            .collect();
        let mut b = Block::new(model, Patterns { columns, n });
        b.alpha = Some(alpha);
        let mut tree = b.data.start_states(20);
        let mut caches = cache(std::slice::from_ref(&b), 1);
        let mut check = |t: &Tree, e: usize| {
            let length = t.edges[e].length;
            let fast = b.eval(&b.terms(t, e, &mut caches[0]), length);
            let fresh = b.eval(&b.terms(t, e, &mut []), length);
            assert!((fast - fresh).abs() < 1e-8, "{fast} vs {fresh}");
            for class in &caches[0] {
                let mut retained = 0;
                for item in class {
                    let entry = item.as_ref().unwrap();
                    if entry.value.is_some() {
                        retained += 1;
                    } else {
                        for (v, _) in entry.children {
                            assert!(v < n || class[v - n].as_ref().unwrap().value.is_some());
                        }
                    }
                }
                assert!(retained > 0 && retained <= class.len() / 2);
            }
        };
        check(&tree, 0);
        for (trial, e) in tree
            .spr_band(2, 5, 5, &mut rng)
            .into_iter()
            .chain(tree.neighbors().into_iter().step_by(101))
        {
            check(&trial, e);
            check(&tree, 0);
        }
        for e in [0, 20, 333, 12] {
            tree.edges[e].length += 0.12;
            check(&tree, e + 1);
        }
    }
}

#[test]
fn packed_protein_matches_dot_with_tails() {
    let mut rng = StdRng::seed_from_u64(160);
    for sites in [1, 3, 4, 5, 6, 7, 96, 257] {
        let mut coeff = Mat::from_fn(20, sites, |_, _| rng.gen_range(-2.0..2.0));
        let exp = VecD::from_fn(20, |_, _| rng.gen_range(0.0..1.0));
        let weights: Vec<_> = (0..sites).map(|_| rng.gen_range(0.0..1.0)).collect();
        let expected: Vec<_> = coeff
            .column_iter()
            .zip(&weights)
            .map(|(col, w)| 0.01 + w * col.dot(&exp).max(0.0))
            .collect();
        let mut actual = vec![0.01; sites];
        pack_protein(&mut coeff);
        add_class(&coeff, &exp, &weights, &mut actual);
        for (a, b) in expected.iter().zip(&actual) {
            assert!((a - b).abs() < 1e-13, "{a} vs {b}");
        }
    }
}

#[test]
#[ignore = "requires generated FASTA and output directory from scripts/vector_panel.py"]
fn long_protein_sweep() {
    let dir = std::path::PathBuf::from(std::env::var("PHYRUST_CASE").unwrap());
    let model = std::env::var("PHYRUST_MODEL").unwrap();
    let a = Alignment::read(&fs::read_to_string(dir.join("input.fa")).unwrap(), true).unwrap();
    let mut b = Block::new(&model, a.patterns(0));
    b.alpha = Some(0.8);
    let mut tree = b.data.start_states(20);
    let blocks = std::slice::from_ref(&b);
    assert!(!cache(blocks, 1)[0].is_empty());
    let initial = b.score(&tree);
    let before = Instant::now();
    let fitted = sweep(&mut tree, blocks);
    let elapsed = before.elapsed().as_secs_f64();
    let fresh = b.score(&tree);
    assert!(fresh >= initial - 1e-6 && (fresh - fitted).abs() < 1e-6);
    let mut caches = cache(blocks, 1);
    let mut tested = 0;
    for e in (0..tree.edges.len()).step_by(97) {
        for (mut trial, _) in tree.around(e) {
            let estimate = optimize(&mut trial, blocks, e, &mut caches);
            if tested % 32 == 0 {
                assert!((estimate - b.score(&trial)).abs() < 1e-6);
            }
            tested += 1;
        }
    }
    assert!(tested > 0);
    fs::write(
        dir.join("sweep.nwk"),
        tree.newick(&a.names, &Supports::new(), 0),
    )
    .unwrap();
    fs::write(dir.join("sweep.stats"),format!("model={model}\ngamma=0.8\nfrequencies={:?}\ninitial={initial}\nlnL={fresh}\nstride={}\nseconds={elapsed}\nnni={tested}\n",b.pi,stride(&b))).unwrap();
}

#[test]
fn mixture_derivatives_match_finite_differences() {
    let a=Alignment::read(">a\nARNDBX-?JAA\n>b\nVRNDBZ-XJAA\n>c\nGYNDZA-?AAA\n>d\nYYNDCQ-?VAA\n>e\nCYNDGE-XJAA\n>f\nARNDXX-?LAA",true).unwrap();
    for model in [
        "LG",
        "WAG+G4",
        "LG+I+G4",
        "WAG+F+I+G4",
        "LGWAG+G4",
        "LGWAG+F+I+G4",
    ] {
        let b = Block::new(model, a.patterns(0));
        let tree = b.data.start_states(20);
        for edge in [0, 4, 7] {
            let terms = b.terms(&tree, edge, &mut []);
            for x in [0.03, 0.25, 1.2] {
                let [value, g, h] = b.derivatives(&terms, x).unwrap();
                assert!((value - b.eval(&terms, x)).abs() < 1e-11);
                let eps = 1e-5;
                let left = b.eval(&terms, x - eps);
                let right = b.eval(&terms, x + eps);
                assert!((g - (right - left) / (2. * eps)).abs() < 1e-6 * (1. + g.abs()));
                let fd = (right - 2. * value + left) / (eps * eps);
                assert!((h - fd).abs() < 0.002 * (1. + h.abs()), "{h} {fd}");
            }
            let mut t = tree.clone();
            let start = t.edges[edge].length;
            let fit = optimize(&mut t, std::slice::from_ref(&b), edge, &mut [vec![]]);
            assert!(fit >= b.eval(&terms, start) - 1e-8);
            assert!((b.score(&t) - fit).abs() < 1e-8);
            let best = maximize(start, 1e-7, 10., |x| b.eval(&terms, x));
            assert!(fit >= b.eval(&terms, best) - 1e-6);
        }
    }
}

#[test]
fn bounded_newton_checks_limits_and_rejects_bad_steps() {
    for (opt, want) in [(-1., 1e-7), (0.37, 0.37), (12., 10.)] {
        let (x, _) = newton_edge(0.5, |x| Some([-(x - opt).powi(2), 2. * (opt - x), -2.])).unwrap();
        assert!((x - want).abs() < 1e-10);
    }
    assert_eq!(newton_edge(0.3, |_| None), Err(0.3));
    assert_eq!(newton_edge(0.3, |_| Some([1., 1., 0.])), Err(0.3));
    assert_eq!(newton_edge(0.3, |x| Some([-x, 1., -1.])), Err(0.3));
}

#[test]
fn gappy_refinement_preserves_likelihood_and_taxa() {
    let n = 32;
    let mut rng = StdRng::seed_from_u64(17017);
    let columns = (0..12)
        .map(|j| {
            let masks = (0..n)
                .map(|i| {
                    if (i + j) % 4 == 0 {
                        (1 << 20) - 1
                    } else {
                        1 << rng.gen_range(0..20)
                    }
                })
                .collect();
            (masks, 1)
        })
        .collect();
    let mut b = [Block::new("LG+G4", Patterns { n, columns })];
    let mut t = b[0].data.start_states(20);
    assert!(gappy_protein(&t, &b));
    let initial = b[0].score(&t);
    let mut score = initial;
    refine_gappy(&mut t, &mut b, &mut score);
    assert!(score >= initial && (score - b[0].score(&t)).abs() < 1e-8);
    let polished = score;
    adaptive_spr(&mut t, &b, &mut score);
    assert!(score >= polished && (score - b[0].score(&t)).abs() < 1e-8);
    assert_eq!(t.splits().len(), n - 3);
    for (col, _) in &mut b[0].data.columns {
        col.fill(1);
    }
    assert!(!gappy_protein(&t, &b));
}

#[test]
fn distant_starts_match_branch_grid_with_invariants() {
    let a=Alignment::read(">a\nAAAAAAAAAACDBZ-?\n>b\nAAAAAAAAAAVDBQXX\n>c\nAAAAAAAAAAGNDZAA\n>d\nAAAAAAAAAAYDCQVV\n>e\nAAAAAAAAAACNGEJJ\n>f\nAAAAAAAAAARNXXLL",true).unwrap();
    let blocks = ["LG+I+G4", "WAG+I+G4"].map(|name| {
        let mut b = Block::new(name, a.patterns(0));
        b.alpha = Some(0.12);
        b.pinv = Some(0.8);
        b
    });
    let base = blocks[0].data.start_states(20);
    for e in [0, 5] {
        let terms = blocks
            .iter()
            .map(|b| b.terms(&base, e, &mut []))
            .collect::<Vec<_>>();
        let score = |x| {
            blocks
                .iter()
                .zip(&terms)
                .map(|(b, c)| b.eval(c, x))
                .sum::<f64>()
        };
        let grid = (0..=400)
            .map(|i| score(10f64.powf(-7. + i as f64 / 50.)))
            .fold(f64::NEG_INFINITY, f64::max);
        for start in [1e-7, 0.5, 10.] {
            let mut t = base.clone();
            t.edges[e].length = start;
            let fit = optimize(&mut t, &blocks, e, &mut [vec![], vec![]]);
            assert!(
                fit >= score(start) - 1e-8 && fit >= grid - 1e-6,
                "{fit} {grid} {start}"
            );
            assert!((fit - score(t.edges[e].length)).abs() < 1e-8);
        }
    }
}

#[test]
fn spr_groups_restore_order_after_cache_reuse() {
    let n = 24;
    let mut rng = StdRng::seed_from_u64(1800);
    let columns = (0..27)
        .map(|j| {
            let masks = (0..n)
                .map(|i| {
                    if (i + j) % 5 == 0 {
                        (1 << 20) - 1
                    } else {
                        1 << rng.gen_range(0..20)
                    }
                })
                .collect();
            (masks, j % 3 + 1)
        })
        .collect();
    let b = [Block::new("WAG+G4", Patterns { n, columns })];
    let t = b[0].data.start_states(20);
    let mut moves = t.spr_band(2, 6, 36, &mut rng);
    let mut workspace = SprWorkspace::new(&b);
    assert!(workspace.rank(&b, &mut []).is_empty());
    for _ in 0..2 {
        moves.reverse();
        let scores = workspace.rank(&b, &mut moves);
        for ((tree, cut), value) in moves.iter_mut().zip(scores) {
            assert!((b[0].score(tree) - value).abs() < 1e-8);
            workspace.refit(&b, tree, *cut);
            assert!(b[0].score(tree) >= value - 1e-8);
        }
    }
}

#[test]
fn topology_key_ignores_numbering_lengths_and_edge_order() {
    let n = 12;
    let tree = Tree::nj(
        (0..n)
            .map(|i| (0..n).map(|j| if i == j { 0. } else { 1. }).collect())
            .collect(),
    );
    let mut renamed = tree.clone();
    renamed.edges.reverse();
    for edge in &mut renamed.edges {
        edge.length += 0.1;
        edge.ends.reverse();
        for v in &mut edge.ends {
            if *v >= n {
                *v = 3 * n - 3 - *v;
            }
        }
    }
    assert_eq!(topology_key(&tree), topology_key(&renamed));
    let mut keys = HashSet::new();
    for (other, _) in tree.neighbors() {
        assert_ne!(topology_key(&tree), topology_key(&other));
        assert!(keys.insert(topology_key(&other)));
    }
}

#[test]
fn pool_keeps_the_incumbent_and_is_reproducible() {
    let n = 16;
    let mut rng = StdRng::seed_from_u64(18);
    let columns = (0..23)
        .map(|_| ((0..n).map(|_| 1 << rng.gen_range(0..20)).collect(), 1))
        .collect();
    let b = [Block::new("LG+G4", Patterns { n, columns })];
    let start = b[0].data.start_states(20).starts(2).pop().unwrap();
    let run = |threads| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| {
                let mut t = start.clone();
                let initial = b[0].score(&t);
                let mut score = initial;
                stochastic_spr(&mut t, &b, &mut score, 18042);
                assert!(score >= initial && (score - b[0].score(&t)).abs() < 1e-8);
                (topology_key(&t), score)
            })
    };
    assert_eq!(run(1), run(4));
}

#[test]
fn separation_matches_split_distance_and_pool_keeps_diverse_alternatives() {
    let n = 6;
    let base = Tree::nj(
        (0..n)
            .map(|i| (0..n).map(|j| if i == j { 0. } else { 1. }).collect())
            .collect(),
    );
    let mut stack = vec![base.clone()];
    let mut seen = HashSet::new();
    let mut trees = Vec::new();
    while let Some(t) = stack.pop() {
        let splits = t.signature();
        if seen.insert(splits.clone()) {
            stack.extend(t.neighbors().into_iter().map(|(tree, _)| tree));
            trees.push((topology_key(&t), splits, t));
        }
    }
    assert_eq!(trees.len(), 105);
    for (a, x, _) in &trees {
        for (b, y, _) in &trees {
            let count = x.iter().filter(|split| !y.contains(split)).count();
            assert_eq!(separated(a, b, n), count >= 2);
        }
    }
    let near = base.neighbors().pop().unwrap().0;
    let far = trees
        .iter()
        .find(|(k, _, _)| separated(&topology_key(&base), k, n))
        .unwrap()
        .2
        .clone();
    let mut candidates = vec![(1., near.clone()), (2., base.clone()), (3., base.clone())];
    let sparse = diverse_pool(candidates.clone());
    assert_eq!(sparse.iter().map(|p| p.0).collect::<Vec<_>>(), [3., 1.]);
    candidates.push((0., far));
    let full = diverse_pool(candidates);
    assert_eq!(full.iter().map(|p| p.0).collect::<Vec<_>>(), [3., 0., 1.]);
}

#[test]
#[ignore = "requires PHYRUST_PANEL pointing at the 100 pool simulations"]
fn shortlist_recall() {
    let dir = std::path::PathBuf::from(std::env::var("PHYRUST_PANEL").unwrap());
    let mut hits = [0; 2];
    let mut distinct = 0;
    for i in 0..100 {
        let model = if i < 50 { "LG" } else { "WAG" };
        let mask = if i % 2 == 0 { "random" } else { "block" };
        let path = dir.join(format!("{model}-{}-{mask}/input.fa", 180000 + i));
        let a = Alignment::read(&fs::read_to_string(path).unwrap(), true).unwrap();
        let b = [Block::new(&format!("{model}+G4"), a.patterns(0))];
        let mut t = b[0].data.start_states(20);
        sweep(&mut t, &b);
        let mut moves = t.spr_band(2, 5, 48, &mut StdRng::seed_from_u64(18042));
        assert_eq!(moves.len(), 48);
        let mut ws = SprWorkspace::new(&b);
        let estimates = ws.rank(&b, &mut moves);
        let mut ranked: Vec<_> = moves.into_iter().zip(estimates).collect();
        ranked.sort_by(|x, y| y.1.total_cmp(&x.1));
        let mut seen = HashSet::new();
        let mut top = [f64::NEG_INFINITY; 2];
        let mut best = f64::NEG_INFINITY;
        for ((mut trial, cut), estimate) in ranked {
            assert!(estimate.is_finite());
            let first = seen.insert(topology_key(&trial));
            ws.refit(&b, &mut trial, cut);
            let value = b[0].score(&trial);
            assert!(value.is_finite());
            best = best.max(value);
            for (j, limit) in [4, 8].into_iter().enumerate() {
                if first && seen.len() <= limit {
                    top[j] = top[j].max(value);
                }
            }
        }
        distinct += seen.len();
        for j in 0..2 {
            hits[j] += usize::from(best - top[j] <= 1e-8);
        }
    }
    assert!(hits[1] >= hits[0]);
    println!(
        "distinct={distinct}, recall@4={}, recall@8={} out of 100",
        hits[0], hits[1]
    );
}

#[test]
fn select_reuses_winning_fit_without_recomputing() {
    use clap::Parser;
    let a = Alignment::read(
        ">a\nARNDCQEGHILK\n>b\nVRNDCLEGHTLK\n>c\nGYKALNQLIPTE\n>d\nGYAALNQLRPTS\n",
        true,
    )
    .unwrap();
    let mut parts = vec![Part {
        name: "all".into(),
        model: "AUTO-BIC".into(),
        sites: (0..12).collect(),
    }];
    let args = Args::parse_from(["phyrust", "test", "--datatype", "aa", "--model", "AUTO-BIC"]);
    let (_, reused) = select(&a, &mut parts, true, &args).unwrap();
    let (tree, b, scores) = reused.expect("single AUTO must return the winning fit");
    let (fresh_tree, fresh_b, fresh_scores) = search(&a, &parts, &args, 0).unwrap();
    assert_eq!(scores, fresh_scores);
    assert_eq!(
        tree.newick(&a.names, &Supports::new(), 0),
        fresh_tree.newick(&a.names, &Supports::new(), 0)
    );
    assert!((b[0].score(&tree) - fresh_b[0].score(&fresh_tree)).abs() < 1e-12);
}

#[test]
fn protein_start_streams_preserve_nj_and_prefix() {
    let n = 24;
    let t = Tree::nj(
        (0..n)
            .map(|i| (0..n).map(|j| if i == j { 0. } else { 1. }).collect())
            .collect(),
    );
    let keys = |count, rep| {
        protein_starts(t.clone(), count, rep)
            .iter()
            .map(topology_key)
            .collect::<Vec<_>>()
    };
    let v = keys(16, 0);
    assert_eq!(v.iter().collect::<HashSet<_>>().len(), 16);
    assert_eq!(v[0], topology_key(&t));
    assert_eq!(keys(3, 0), v[..3]);
    assert_ne!(keys(3, 1), v[..3]);
}

#[test]
fn start_batches_respect_thread_and_profile_limits() {
    let mib = 1024 * 1024;
    assert_eq!(start_width(16, 16, mib), 16);
    assert_eq!(start_width(8, 8, mib), 8);
    assert_eq!(start_width(3, 2, mib), 2);
    assert_eq!(start_width(16, 8, 32 * mib), 4);
    assert_eq!(start_width(16, 8, 129 * mib), 1);
    assert_eq!(start_width(1, 16, 1), 1);
}

#[test]
fn parallel_protein_starts_preserve_order_and_winner() {
    use clap::Parser;
    let a=Alignment::read(">a\nARNDCQEGHILK\n>b\nVRNDCLEGHTLK\n>c\nGYKALNQLIPTE\n>d\nGYAALNQLRPTS\n>e\nLGATCSPKVKNA\n>f\nFGATCSVKINGA\n",true).unwrap();
    let parts = [Part {
        name: "all".into(),
        model: "LG+G4".into(),
        sites: (0..12).collect(),
    }];
    let args = Args::parse_from([
        "phyrust", "test", "--model", "LG+G4", "--starts", "5", "--search", "SPR",
    ]);
    let run = |threads| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| {
                let (tree, b, scores) = search(&a, &parts, &args, 0).unwrap();
                assert_eq!(scores.len(), 5);
                assert!(
                    (b[0].score(&tree) - scores.iter().copied().fold(f64::NEG_INFINITY, f64::max))
                        .abs()
                        < 1e-8
                );
                (tree.newick(&a.names, &Supports::new(), 0), scores)
            })
    };
    assert_eq!(run(1), run(4));
}

#[test]
fn ranking_slots_are_shared_by_the_batch() {
    for threads in [4, 8] {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| {
                let mut b = [Block::new(
                    "LG+G4",
                    Patterns {
                        n: 6,
                        columns: vec![(vec![1, 2, 4, 8, 16, 32], 1)],
                    },
                )];
                for active in [1, 2, 4, threads] {
                    let expected = (threads / active).max(1);
                    b[0].concurrent_starts = active;
                    assert_eq!(ranking_workers(&b, usize::MAX), expected);
                    assert_eq!(SprWorkspace::new(&b).slots.len(), expected);
                }
            });
    }
}

#[test]
#[ignore = "export the three common protein starts for PHYRUST_BUDGET"]
fn export_budget_starts() {
    let dir = std::path::PathBuf::from(std::env::var("PHYRUST_BUDGET").unwrap());
    for n in [100, 250, 500, 1000] {
        let folder = dir.join(n.to_string());
        let a =
            Alignment::read(&fs::read_to_string(folder.join("input.fa")).unwrap(), true).unwrap();
        assert_eq!(a.names.len(), n);
        let starts = protein_starts(a.patterns(0).start_states(20), 3, 0);
        assert_eq!(starts.len(), 3);
        for (i, t) in starts.iter().enumerate() {
            fs::write(
                folder.join(format!("start{i}.nwk")),
                t.newick(&a.names, &Supports::new(), 0),
            )
            .unwrap();
        }
    }
}

#[test]
fn protein_tips_and_scales_match_scalar_masks() {
    let n = 6;
    let masks = [1, 1 << 19, 3, (1 << 20) - 1, 0xF0F0, 1 << 10, (1 << 20) - 1];
    let columns = masks.iter().map(|&m| (vec![m; n], 1)).collect();
    let b = Block::new("WAG+G4", Patterns { n, columns });
    let tree = b.data.start_states(20);
    let links = adjacency(&tree);
    let mut logs = vec![0.; masks.len()];
    let pruning = Pruning {
        block: &b,
        kernel: b.primary_kernel(),
        tree: &tree,
        links: &links,
        rate: 1.,
        scale: &mut logs,
    };
    let mut value = pruning.project(0, 0.07, None);
    let p = b.primary_kernel().projection(0.07);
    let mut expected = Mat::from_fn(20, masks.len(), |i, j| {
        (0..20)
            .filter(|k| masks[j] & (1 << k) != 0)
            .map(|k| p[(i, k)])
            .sum::<f64>()
    });
    assert_eq!(value, expected);
    value.column_mut(0).fill(0.);
    expected.column_mut(0).fill(0.);
    Pruning::normalize(&mut value, &mut logs);
    for (j, mut col) in expected.column_iter_mut().enumerate() {
        let v = col.max();
        if v > 0. {
            col /= v;
            assert_eq!(logs[j], v.ln());
        } else {
            assert_eq!(logs[j], 0.);
        }
    }
    assert_eq!(value, expected);
}

#[test]
fn bounded_pairs_cover_shortest_neighbourhoods() {
    let n = 16;
    let mut t = Tree::nj(
        (0..n)
            .map(|i| (0..n).map(|j| if i == j { 0. } else { 1. }).collect())
            .collect(),
    );
    for (i, e) in t.edges.iter_mut().enumerate() {
        e.length = (i + 1) as f64 / 100.;
    }
    let mut lengths = t
        .paired()
        .iter()
        .map(|(_, i, j, _)| t.edges[*i].length + t.edges[*j].length)
        .collect::<Vec<_>>();
    lengths.sort_by(f64::total_cmp);
    let selected = t.pair_moves(3);
    assert_eq!(selected.len(), 42);
    for (group, chunk) in selected.chunks(14).enumerate() {
        let mut seen = HashSet::from([t.signature()]);
        for patch in chunk {
            let x = patch.apply(&t);
            let (i, j) = (&patch.i, &patch.j);
            assert_eq!(t.edges[*i].length + t.edges[*j].length, lengths[group * 14]);
            assert_eq!(x.signature().len(), n - 3);
            assert!(seen.insert(x.signature()));
        }
    }
    assert!(t.pair_moves(0).is_empty());
}

#[test]
#[ignore = "requires PHYRUST_SCALE containing the three core_panel simulations"]
fn paired_stage_from_nj() {
    let dir = std::path::PathBuf::from(std::env::var("PHYRUST_SCALE").unwrap());
    for n in [1000, 2500, 5000] {
        let path = dir.join(n.to_string()).join("input.fa");
        let a = Alignment::read(&fs::read_to_string(path).unwrap(), true).unwrap();
        assert_eq!(a.names.len(), n);
        let mut b = Block::new("LG+G4", a.patterns(0));
        b.alpha = Some(0.8);
        let t = b.data.start_states(20);
        let before = b.score(&t);
        let blocks = std::slice::from_ref(&b);
        let (after, value) =
            paired_protein(&t, blocks, before).unwrap_or_else(|| (t.clone(), before));
        let fresh = b.score(&after);
        assert!(fresh >= before - 1e-8 && (value - fresh).abs() < 1e-8);
        let changed = topology_key(&t) != topology_key(&after);
        println!("paired {n} {before} {fresh} {changed}");
    }
}

#[test]
fn derivative_tiles_match_scalar_with_odd_tails() {
    let mut rng = StdRng::seed_from_u64(1914);
    for sites in [0, 1, 3, 4, 5, 7, 8, 33, 64, 259] {
        let mut coeff = Mat::from_fn(20, sites, |_, _| rng.gen_range(-2.0..2.0));
        let factors = VecD::from_fn(20, |_, _| rng.gen_range(-1.0..1.0));
        let scale: Vec<f64> = (0..sites).map(|_| rng.gen_range(0.0..1.0)).collect();
        let mut dst = vec![0.125; sites];
        let expected: Vec<_> = coeff
            .column_iter()
            .zip(&scale)
            .map(|(x, w)| 0.125 + x.dot(&factors) * w)
            .collect();
        pack_protein(&mut coeff);
        let done =
            crate::simd::derivative_tiles(coeff.as_slice(), factors.as_slice(), &scale, &mut dst);
        assert_eq!(
            done,
            if crate::simd::enabled() {
                sites / 4 * 4
            } else {
                0
            }
        );
        for j in 0..done {
            assert!((expected[j] - dst[j]).abs() < 1e-13);
        }
        assert!(dst[done..].iter().all(|v| *v == 0.125));
    }
}

#[test]
fn shared_plan_marks_only_affected_ancestors() {
    let n = 257;
    let b = Block::new(
        "LG+G4",
        Patterns {
            n,
            columns: vec![((0..n).map(|j| 1 << (j % 20)).collect(), 1)],
        },
    );
    let mut t = b.data.start_states(20);
    let mut slots = cache(std::slice::from_ref(&b), 1);
    if slots[0].is_empty() {
        return;
    }
    let edge = 0;
    b.terms(&t, edge, &mut slots[0]);
    let changes = |tree: &Tree| {
        let links = adjacency(tree);
        let pruning = Pruning {
            block: &b,
            kernel: b.primary_kernel(),
            tree,
            links: &links,
            rate: 1.,
            scale: &mut [],
        };
        let [a, c] = tree.edges[edge].ends;
        let mut plan = Vec::new();
        pruning.plan(a, c, &slots[0][0], &mut plan);
        pruning.plan(c, a, &slots[0][0], &mut plan);
        plan.len()
    };
    assert_eq!(changes(&t), 0);
    t.edges[edge].length += 0.1;
    assert_eq!(changes(&t), 0);
    t.edges[1].length += 0.1;
    assert!((1..n - 2).contains(&changes(&t)));
    let fast = b.terms(&t, edge, &mut slots[0]);
    let fresh = b.terms(&t, edge, &mut []);
    assert!((b.eval(&fast, 0.12) - b.eval(&fresh, 0.12)).abs() < 1e-8);
}

#[test]
fn new_empirical_matrices_freerate_and_proportional_partitions() {
    let a = Alignment::read(
        ">a\nARNDCQEGHILKMFPSTWYV\n>b\nVRNDCQEGHILKMFPSTWYV\n>c\nGYNDCQEGHILKMFPSTWYV\n>d\nYYNDCQEGHILKMFPSTWYV\n",
        true,
    )
    .unwrap();
    let data = a.patterns(0);
    for name in ["JTT", "VT", "MTREV", "CPREV", "Q.PFAM"] {
        let b = Block::new(name, data.clone());
        let p = b.primary_kernel().projection(0.25);
        let pi = b.primary_kernel().root.map(|x| x * x);
        assert!((pi.sum() - 1.).abs() < 1e-12, "{name}");
        let q = b.primary_kernel().projection(1e-7);
        assert!(
            ((1. - pi.dot(&q.diagonal())) / 1e-7 - 1.).abs() < 1e-4,
            "{name}"
        );
        for i in 0..20 {
            assert!((p.row(i).sum() - 1.).abs() < 1e-12);
            for j in 0..20 {
                assert!((pi[i] * p[(i, j)] - pi[j] * p[(j, i)]).abs() < 1e-12);
            }
        }
    }
    assert_eq!(parameters("LG+R2"), 2);
    assert_eq!(parameters("LG+F+R3"), 23);
    assert_eq!(parameters("GTR+R4"), 14);
    assert!(canonical("LG+G4+R2").is_err());
    assert!(canonical("LG+R2+R3").is_err());
    let mut fr = Block::new("Q.PFAM+R3", data.clone());
    let mut t = data.start_states(20);
    let before = fr.score(&t);
    fr.update(&t);
    let after = fr.score(&t);
    assert!(after >= before - 1e-8);
    let cats = fr.freerate.as_ref().unwrap();
    assert!((cats.iter().map(|c| c.1).sum::<f64>() - 1.0).abs() < 1e-12);
    assert!((cats.iter().map(|c| c.0 * c.1).sum::<f64>() - 1.0).abs() < 1e-12);

    // Edge-proportional partition rates: conserved block vs divergent block.
    let slow = Alignment::read(
        ">a\nAAAAAAAAAA\n>b\nAAAAAAAAAA\n>c\nAAAAAAAAAA\n>d\nAAAAAAAAAV\n",
        true,
    )
    .unwrap();
    let fast = Alignment::read(
        ">a\nARNDCQEGHI\n>b\nLKMFPSTWYV\n>c\nQEGHILKMFP\n>d\nSTWYVARNDC\n",
        true,
    )
    .unwrap();
    let mut blocks = vec![
        Block::new("LG", slow.patterns(0)),
        Block::new("LG", fast.patterns(0)),
    ];
    sweep(&mut t, &blocks);
    let before_prop: f64 = blocks.iter().map(|b| b.score(&t)).sum();
    optimize_part_rates(&mut t, &mut blocks);
    let after_prop: f64 = blocks.iter().map(|b| b.score(&t)).sum();
    assert!(after_prop >= before_prop - 1e-6);
    assert!(blocks[1].part_rate > blocks[0].part_rate);
    assert!(((blocks[0].part_rate + blocks[1].part_rate) * 0.5 - 1.0).abs() < 1e-12);
}

#[test]
fn profile_mixtures_c10_c20_match_iqtree_and_derivatives() {
    assert_eq!(canonical("LG+G4+C10").unwrap(), "LG+C10+G4");
    assert_eq!(canonical("Q.pfam+R3+C20").unwrap(), "Q.PFAM+C20+R3");
    assert!(canonical("LG+C10+C20").is_err());
    assert!(canonical("LG+C10+F").is_err());
    assert!(canonical("LGWAG+C10").is_err());
    assert!(canonical("GTR+C10").is_err());
    assert_eq!(parameters("LG+C10"), 0);
    assert_eq!(parameters("LG+C20+G4"), 1);

    let a = Alignment::read(
        ">a\nARNDCQEGHILKMFPSTWYV\n>b\nVRNDCQEGHILKMFPSTWYV\n>c\nGYNDCQEGHILKMFPSTWYV\n>d\nYYNDCQEGHILKMFPSTWYV\n",
        true,
    )
    .unwrap();
    let data = a.patterns(0);
    // Exact quartet ((a:0.1,b:0.1):0.05,c:0.2,d:0.2);
    let mut t = Tree {
        n: 4,
        edges: vec![
            crate::tree::Edge {
                ends: [0, 4],
                length: 0.1,
            },
            crate::tree::Edge {
                ends: [1, 4],
                length: 0.1,
            },
            crate::tree::Edge {
                ends: [4, 5],
                length: 0.05,
            },
            crate::tree::Edge {
                ends: [2, 5],
                length: 0.2,
            },
            crate::tree::Edge {
                ends: [3, 5],
                length: 0.2,
            },
        ],
    };
    let c10 = Block::new("LG+C10", data.clone());
    assert_eq!(c10.categories(), 10);
    // IQ-TREE 2 LG+FMIX{C10pi1..10} uniform rate exact reference: -100.6939
    let ll_c10 = c10.score(&t);
    assert!(
        (ll_c10 - (-100.6939)).abs() < 1e-4,
        "LG+C10 mismatch vs IQ-TREE 2: got {ll_c10}"
    );
    // Check analytical derivatives vs finite difference on C10.
    let terms = c10.terms(&t, 2, &mut []);
    let x = 0.05;
    let [v0, g, h] = c10.derivatives(&terms, x).unwrap();
    let eps = 1e-4;
    let vp = c10.eval(&terms, x + eps);
    let vm = c10.eval(&terms, x - eps);
    assert!((v0 - ll_c10).abs() < 1e-10);
    assert!((g - (vp - vm) / (2. * eps)).abs() < 1e-4);
    assert!((h - (vp - 2. * v0 + vm) / (eps * eps)).abs() < 1e-2);

    // Check LG+C10+G4 and LG+C20+G4 (40 and 80 classes) at alpha = 0.02 vs IQ-TREE 2.
    let mut c10g4 = Block::new("LG+C10+G4", data.clone());
    assert_eq!(c10g4.categories(), 40);
    c10g4.alpha = Some(0.02);
    let ll_c10g4 = c10g4.score(&t);
    assert!(
        (ll_c10g4 - (-92.6115)).abs() < 5e-3,
        "LG+C10+G4 mismatch vs IQ-TREE 2: got {ll_c10g4}"
    );

    let mut c20g4 = Block::new("LG+C20+G4", data);
    assert_eq!(c20g4.categories(), 80);
    c20g4.alpha = Some(0.02);
    let ll_c20g4 = c20g4.score(&t);
    assert!(
        (ll_c20g4 - (-92.4210)).abs() < 5e-3,
        "LG+C20+G4 mismatch vs IQ-TREE 2: got {ll_c20g4}"
    );
    // Sweep optimization must improve likelihood cleanly with 80 classes.
    let after = sweep(&mut t, std::slice::from_ref(&c20g4));
    assert!(after >= ll_c20g4 - 1e-8);
}

#[test]
fn auto_full_selects_extended_models_on_guide_tree() {
    let a = Alignment::read(
        ">a\nARNDCQEGHILKMFPSTWYVARNDCQEGHILKMFPSTWYV\n\
         >b\nVRNDCQEGHILKMFPSTWYVARNDCQEGHILKMFPSTWYV\n\
         >c\nGYNDCQEGHILKMFPSTWYVLKMFPSTWYVARNDCQEGHI\n\
         >d\nYYNDCQEGHILKMFPSTWYVLKMFPSTWYVARNDCQEGHL\n",
        true,
    )
    .unwrap();
    let args = Args {
        input: String::new(),
        model: "AUTO-FULL".into(),
        partitions: None,
        datatype: Some("aa".into()),
        starts: 1,
        search: "NNI".into(),
        threads: 1,
        bootstrap: 0,
        support: "bootstrap".into(),
        seed: None,
        tree: None,
        evaluate: false,
        test_trees: None,
        proportional: false,
        merge_partitions: false,
        scfl: false,
        gcf: false,
        asr: false,
        nj_only: false,
        guided: false,
        sitefreq: None,
        matrix: None,
        no_signals: true,
    };
    let mut parts = vec![Part {
        name: "all".into(),
        model: "AUTO-FULL".into(),
        sites: (0..a.rows[0].len()).collect(),
    }];
    let (report, reused) = select(&a, &mut parts, true, &args).unwrap();
    assert!(reused.is_none());
    assert!(report.contains("selection_basis=guide-tree"));
    assert!(report.contains("criterion=BIC"));
    assert!(report.contains("Q.PFAM+G4"));
    assert!(report.contains("MTREV+G4"));
    assert!(report.contains("CPREV+G4"));
    assert!(report.contains("+C10") && report.contains("+C20") && report.contains("+R3"));
    assert!(report.matches("candidate=").count() >= 25);
    assert!(!parts[0].model.starts_with("AUTO-"));

    // DNA AUTO-FULL evaluates 24 classic models + 6 FreeRate models = 30 candidates.
    let dna = Alignment::parse(
        ">a\nACGTACGTACGTAAAACCCCGGGGTTTTACGTACGT\n\
         >b\nACGTACGTACGTAAAACCCCGGGGTTTCACGTACGT\n\
         >c\nTGCAACGTACGTGGGGCCCCAAAATTTTACGTACGA\n\
         >d\nTGCAACGTACGTGGGGCCCCAAAATTTCACGTACGA\n",
    )
    .unwrap();
    let mut dna_parts = vec![Part {
        name: "all".into(),
        model: "AUTO-FULL-AIC".into(),
        sites: (0..dna.rows[0].len()).collect(),
    }];
    let (dna_report, _) = select(&dna, &mut dna_parts, false, &args).unwrap();
    assert!(dna_report.contains("selection_basis=guide-tree"));
    assert!(dna_report.contains("criterion=AIC"));
    assert!(dna_report.matches("candidate=").count() >= 28);
    assert!(
        dna_report.contains("TIM2+G4")
            && dna_report.contains("TVM+G4")
            && dna_report.contains("SYM+G4")
    );
    assert!(
        dna_report.contains("+R2") && dna_report.contains("+R3") && dna_report.contains("+I+R3")
    );
}

#[test]
fn c60_and_em_mixture_weights_improve_likelihood_monotonically() {
    assert_eq!(canonical("LG+G4+W+C60").unwrap(), "LG+C60+W+G4");
    assert_eq!(canonical("LGWAG+G4+W").unwrap(), "LGWAG+W+G4");
    assert!(canonical("LG+W").is_err());
    assert!(canonical("LG+C60+F").is_err());
    assert_eq!(parameters("LG+C60"), 0);
    assert_eq!(parameters("LG+C60+W+G4"), 60);
    assert_eq!(parameters("LG+C20+W"), 19);
    assert_eq!(parameters("LG+C10+W"), 9);
    assert_eq!(parameters("LGWAG+W"), 1);

    // Hydrophobic-dominated alignment where EM should heavily upweight hydrophobic profiles.
    let a = Alignment::read(
        ">a\nIIILVVVVLLLIIMMMVVLLIIIVVVLLLM\n\
         >b\nIIILVVVVLLLIIMMMVVLLIIIVVVLLLI\n\
         >c\nVVVLLLLLIIIVVMMMLLVVVVVLLLIIMV\n\
         >d\nVVVLLLLLIIIVVMMMLLVVVVVLLLIIMI\n",
        true,
    )
    .unwrap();
    let data = a.patterns(0);
    let mut t = data.start_states(20);
    let c60 = Block::new("LG+C60+G4", data.clone());
    assert_eq!(c60.categories(), 240);
    assert!(c60.score(&t).is_finite());

    let fixed = Block::new("LG+C10", data.clone());
    sweep(&mut t, std::slice::from_ref(&fixed));
    let ll_fixed = fixed.score(&t);

    let mut opt = Block::new("LG+C10+W", data);
    opt.optimize_mixture_weights(&t);
    let ll_opt = opt.score(&t);
    let w_sum: f64 = opt.kernels.iter().map(|&(_, w)| w).sum();
    assert!((w_sum - 1.0).abs() < 1e-12);
    assert!(
        ll_opt > ll_fixed + 10.0,
        "expected EM +W to substantially beat fixed C10 on hydrophobic alignment: fixed={ll_fixed} opt={ll_opt}"
    );
}

#[test]
fn greedy_partition_merge_combines_identical_and_separates_divergent() {
    assert_eq!(format_site_ranges(&[0, 1, 2, 5, 6, 9]), "1-3, 6-7, 10");
    // g1 (1-40) and g2 (41-80): identical AT-rich slow process;
    // g3 (81-120): strongly divergent GC-rich process.
    let at_a = "AAATTTAAATAAATTTTAAA".repeat(2);
    let at_b = "AAATTTAAATAAATTTTAAA".repeat(2);
    let at_c = "AAATTTAAATAAATTTTATT".repeat(2);
    let at_d = "AAATTTAAATAAATTTTATT".repeat(2);
    let gc_a = "CCCGGGCCCGCCCGGGGCCC".repeat(2);
    let gc_b = "CCCGGGCCCGCCCGGGGCCG".repeat(2);
    let gc_c = "GGGCCCGGGCGGGCCCCGGG".repeat(2);
    let gc_d = "GGGCCCGGGCGGGCCCCGGC".repeat(2);
    let fasta = format!(
        ">a\n{at_a}{at_a}{gc_a}\n>b\n{at_b}{at_b}{gc_b}\n>c\n{at_c}{at_c}{gc_c}\n>d\n{at_d}{at_d}{gc_d}\n"
    );
    let a = Alignment::parse(&fasta).unwrap();
    let mut parts = vec![
        Part {
            name: "g1".into(),
            model: "AUTO-FULL".into(),
            sites: (0..40).collect(),
        },
        Part {
            name: "g2".into(),
            model: "AUTO-FULL".into(),
            sites: (40..80).collect(),
        },
        Part {
            name: "g3".into(),
            model: "AUTO-FULL".into(),
            sites: (80..120).collect(),
        },
    ];
    let args = Args {
        input: String::new(),
        model: "PARTITIONED".into(),
        partitions: None,
        datatype: Some("nt".into()),
        starts: 1,
        search: "NNI".into(),
        threads: 1,
        bootstrap: 0,
        support: "bootstrap".into(),
        seed: None,
        tree: None,
        evaluate: false,
        test_trees: None,
        proportional: true,
        merge_partitions: true,
        scfl: false,
        gcf: false,
        asr: false,
        nj_only: false,
        guided: false,
        sitefreq: None,
        matrix: None,
        no_signals: true,
    };
    let report = merge_partitions(&a, &mut parts, false, &args, None).unwrap();
    assert!(report.contains("partition_merge=greedy-bic"));
    assert!(report.contains("initial_partitions=3"));
    // g1 and g2 must merge into a single partition while g3 stays separate.
    assert_eq!(
        parts.len(),
        2,
        "expected 2 merged partitions, got report:\n{report}"
    );
    assert!(parts
        .iter()
        .any(|p| p.sites.len() == 80 && p.name.contains("g1") && p.name.contains("g2")));
    assert!(parts.iter().any(|p| p.sites.len() == 40 && p.name == "g3"));
}

#[test]
fn protein_fo_frequencies_improve_likelihood() {
    let fasta = "\
>a\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQ\n\
>b\nMKTAYIAKQRQISFVKSQFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQ\n\
>c\nMKTAYVAKQRQISFVKSQFSRQLEERLGLIDVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRK\n\
>d\nMRTAYVAKQRQISFVKSQFSRQLEERLGLIDVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFDVVHSLAKWKRK\n\
>e\nMRTAYVAKQRQITFVKSHFSRQLEDRLGLIDVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFDVVHSLAQWKRK\n";
    let a = Alignment::read(fasta, true).unwrap();
    let d = a.patterns(0);
    let mut t_f = d.start_states(20);
    let mut b_f = [Block::new("LG+F+G4", d.clone())];
    for _ in 0..3 {
        sweep(&mut t_f, &b_f);
        b_f[0].update(&t_f);
    }
    let ll_f = b_f[0].score(&t_f);

    let mut t_fo = d.start_states(20);
    let mut b_fo = [Block::new("LG+FO+G4", d)];
    for _ in 0..3 {
        sweep(&mut t_fo, &b_fo);
        b_fo[0].update(&t_fo);
    }
    let ll_fo = b_fo[0].score(&t_fo);
    assert!(
        ll_fo >= ll_f - 1e-4,
        "expected LG+FO+G4 ({ll_fo}) >= LG+F+G4 ({ll_f})"
    );
    let sum_pi: f64 = b_fo[0].pi.iter().sum();
    assert!((sum_pi - 1.0).abs() < 1e-9);
    assert!(canonical("LGWAG+FO").is_err());
    assert!(canonical("LG+F+FO").is_err());
    assert_eq!(canonical("JC69+FO").unwrap(), "F81+FO");
    assert_eq!(canonical("K80+FO").unwrap(), "HKY85+FO");
}

#[test]
fn dna_block_from_ml_model_matches_exact_likelihood() {
    let fasta = "\
>a\nACGTTTGCAACCGGTTACGTTTGCAACCGGTTACGTTTGCAACCGGTT\n\
>b\nACGTTTGCATCCGGTTACGTTTGCATCCGGTTACGTTTGCATCCGGTT\n\
>c\nACATTTGCAACCGGTCACATTTGCAACCGGTCACATTTGCAACCGGTC\n\
>d\nACATTCGCAACCGGTCACATTCGCAACCGGTCACATTCGCAACCGGTC\n\
>e\nGCATTCGCAACCGGTCGCATTCGCAACCGGTCGCATTCGCAACCGGTC\n";
    let d = Alignment::parse(fasta).unwrap().patterns(0);
    let (t, m, score, _) = crate::ml::search(&d, "GTR+FO+G4", 1, false);
    let blk = Block::from_dna_model("GTR+FO+G4", d, &m);
    assert!(
        (blk.score(&t) - score).abs() < 1e-8,
        "linked {} vs ml {}",
        blk.score(&t),
        score
    );
}
