use crate::{
    data::Patterns,
    ml::{search, Model},
    tree::Tree,
};
use rayon::prelude::*;
use std::fmt::Write;

pub struct Criteria {
    pub k: usize,
    pub aic: f64,
    pub aicc: Option<f64>,
    pub bic: f64,
}
impl Criteria {
    pub fn new(name: &str, taxa: usize, sites: usize, lnl: f64) -> Self {
        // Count three empirical base frequencies for unequal-frequency models.
        let k = 2 * taxa - 3
            + match name.split('+').next().unwrap() {
                "JC69" => 0,
                "K80" => 1,
                "K81" => 2,
                "F81" => 3,
                "HKY85" => 4,
                "K81UF" | "TN93" | "SYM" => 5,
                "TIM2" | "TIM3" => 6,
                "TVM" => 7,
                "GTR" => 8,
                _ => unreachable!(),
            }
            + usize::from(name.contains("+I"))
            + usize::from(name.contains("+G4"));
        Self::from_count(k, sites, lnl)
    }
    pub fn from_count(k: usize, sites: usize, lnl: f64) -> Self {
        let p = k as f64;
        let aic = 2. * (p - lnl);
        let aicc = (sites > k + 1).then(|| aic + 2. * p * (p + 1.) / (sites - k - 1) as f64);
        Self {
            k,
            aic,
            aicc,
            bic: p * (sites as f64).ln() - 2. * lnl,
        }
    }
    pub fn value(&self, criterion: &str) -> f64 {
        match criterion {
            "AIC" => self.aic,
            "AICc" => self.aicc.unwrap_or(f64::INFINITY),
            _ => self.bic,
        }
    }
}

pub struct Fit {
    pub name: String,
    pub tree: Tree,
    pub model: Model,
    pub score: f64,
    pub stats: String,
}
pub fn fit(d: &Patterns, request: &str, starts: usize, spr: bool) -> Result<Fit, String> {
    let sites = d.columns.iter().map(|(_, w)| w).sum();
    let criterion = request.strip_prefix("AUTO-");
    let names = if criterion.is_some() {
        ["JC69", "K80", "HKY85", "GTR", "F81", "TN93"]
            .iter()
            .flat_map(|base| ["", "+G4", "+I", "+I+G4"].map(|suffix| format!("{base}{suffix}")))
            .collect()
    } else {
        vec![request.to_owned()]
    };
    let evaluated: Vec<_> = if names.len() > 1 && rayon::current_num_threads() > 1 {
        let _scope = crate::ml::DnaCacheScope::enter(names.len().min(rayon::current_num_threads()));
        names
            .into_par_iter()
            .map(|name| {
                let res = search(d, &name, starts, spr);
                (name, res)
            })
            .collect()
    } else {
        names
            .into_iter()
            .map(|name| {
                let res = search(d, &name, starts, spr);
                (name, res)
            })
            .collect()
    };
    let mut best = None;
    let mut min = f64::INFINITY;
    let mut rows = String::new();
    for (name, (tree, model, score, scores)) in evaluated {
        if !score.is_finite() {
            return Err(format!("invalid likelihood for {name}"));
        }
        let c = Criteria::new(&name, d.n, sites, score);
        let aicc = c.aicc.map(|x| x.to_string()).unwrap_or_default();
        if criterion.is_some() {
            writeln!(
                rows,
                "candidate={name}\t{score}\t{}\t{}\t{aicc}\t{}",
                c.k, c.aic, c.bic
            )
            .unwrap();
        }
        let merit = c.value(criterion.unwrap_or("BIC"));
        if merit < min {
            min = merit;
            let method = if spr { "SPR" } else { "NNI" };
            let mut stats = format!(
                "k={}\nAIC={}\nBIC={}\nstarts={}\nstart_lnL={scores:?}\nsearch={method}\n",
                c.k,
                c.aic,
                c.bic,
                scores.len()
            );
            if !aicc.is_empty() {
                writeln!(stats, "AICc={aicc}").unwrap();
            }
            best = Some(Fit {
                name,
                tree,
                model,
                score,
                stats,
            });
        }
    }
    let mut fit = best.ok_or("AICc undefined: need more sites than k+1")?;
    if let Some(key) = criterion {
        writeln!(fit.stats, "criterion={key}").unwrap();
    }
    fit.stats.push_str(&rows);
    Ok(fit)
}
