mod data;
mod linked;
mod ml;
mod pmsf;
mod selection;
mod signal;
mod simd;
#[cfg(test)]
mod tests;
mod tree;
mod unrest;

use clap::Parser;
use data::Alignment;
use ml::search;
use rayon::prelude::*;
use std::{fs, time::Instant};
use tree::Supports;

#[derive(Parser)]
#[command(
    version,
    about = "PhyRust DNA/protein ML search (NJ, NNI/SPR, FreeRate, partitions, fast support, diagnostics)"
)]
struct Args {
    /// Aligned FASTA or relaxed PHYLIP
    input: String,
    #[arg(long, default_value="JC69", value_parser=parse_model)]
    model: String,
    /// Partition file with one MODEL, name = ranges per line. Use --model PARTITIONED.
    #[arg(long)]
    partitions: Option<String>,
    #[arg(long,value_parser=["nt","aa"])]
    datatype: Option<String>,
    #[arg(long, default_value_t = 1)]
    starts: usize,
    #[arg(long,default_value="NNI",value_parser=["NNI","SPR"])]
    search: String,
    #[arg(long, default_value_t = 1)]
    threads: usize,
    #[arg(long, default_value_t = 0)]
    bootstrap: usize,
    /// Branch support method: bootstrap (FBP), tbe, ufb (Ultrafast Bootstrap), sh-alrt, sh-alrt+ufb, abayes, or none.
    #[arg(long, default_value="bootstrap", value_parser=["bootstrap","tbe","ufb","sh-alrt","sh-alrt+ufb","abayes","none"])]
    support: String,
    /// Optional explicit PRNG seed for reproducible multi-start, SPR, bootstrap, and UFBoot runs.
    #[arg(long)]
    seed: Option<u64>,
    /// User-supplied Newick tree: used as starting tree for search, or kept fixed with --evaluate.
    #[arg(long)]
    tree: Option<String>,
    /// Keep --tree topology fixed and optimize branch lengths, model parameters, and diagnostics only.
    #[arg(long)]
    evaluate: bool,
    /// Evaluate a Newick file of candidate topologies (2+ trees) with KH, SH, AU, and ELW tests (.tests.tsv).
    #[arg(long)]
    test_trees: Option<String>,
    /// Edge-proportional partition rates (one relative rate multiplier per partition).
    #[arg(long)]
    proportional: bool,
    /// Greedily merge partitions that improve BIC (PartitionFinder / MFP+MERGE style).
    #[arg(long)]
    merge_partitions: bool,
    /// Compute likelihood-based site concordance factors (sCF_L) in signals.tsv.
    #[arg(long)]
    scfl: bool,
    /// Fit per-partition ML gene trees (.loci.treefile) and compute gene concordance factors (gCF).
    #[arg(long)]
    gcf: bool,
    /// Reconstruct empirical Bayes marginal ancestral sequences (.state, .asr.fa, .asr.treefile).
    #[arg(long)]
    asr: bool,
    #[arg(long)]
    nj_only: bool,
    /// Protein SPR: prioritize ambiguous/conflicting edges and stop converged starts early.
    /// Use --starts to set the maximum number of starts.
    #[arg(long)]
    guided: bool,
    /// Load per-site amino-acid equilibrium frequencies (IQ-TREE .sitefreq format) for PMSF.
    #[arg(long)]
    sitefreq: Option<String>,
    /// Load a custom 20-state empirical amino-acid matrix in PAML/QMaker format (use with --model CUSTOM[+F/+FO/+G4/+R.../+C60+PMSF]).
    #[arg(long)]
    matrix: Option<String>,
    /// Skip writing the quartet site concordance and composition reports.
    #[arg(long)]
    no_signals: bool,
}

fn parse_model(value: &str) -> Result<String, String> {
    if linked::protein(value) {
        return linked::canonical(value);
    }
    if matches!(
        value,
        "PARTITIONED"
            | "AUTO-BIC"
            | "AUTO-AIC"
            | "AUTO-AICc"
            | "AUTO-FULL"
            | "AUTO-FULL-BIC"
            | "AUTO-FULL-AIC"
            | "AUTO-FULL-AICc"
    ) {
        return Ok(value.to_string());
    }
    let canon = linked::canonical(value)?;
    let base = canon.split('+').next().unwrap();
    if base == "UNREST" {
        if canon.contains("+F") || canon.contains("+R") {
            return Err("UNREST supports optional +I and +G4 modifiers only".into());
        }
        return Ok(canon);
    }
    if matches!(
        base,
        "JC69"
            | "K80"
            | "HKY85"
            | "GTR"
            | "F81"
            | "TN93"
            | "K81"
            | "K81UF"
            | "TIM2"
            | "TIM3"
            | "TVM"
            | "SYM"
    ) {
        Ok(canon)
    } else {
        Err("expected AUTO-AIC, AUTO-AICc, AUTO-BIC, AUTO-FULL(-BIC/-AIC/-AICc), PARTITIONED, DNA (JC69, K80, F81, HKY85, K81, K81UF, TN93, TIM2, TIM3, TVM, SYM, GTR, UNREST), or protein (LG, WAG, POISSON, LGWAG, JTT, VT, mtREV, cpREV, Q.pfam, CUSTOM with --matrix) with optional +C10/+C20/+C60, +W, +PMSF, +F/+FO, +I, +G4 or +R2/+R3/+R4".into())
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = Args::parse();
    let now = Instant::now();
    if let Some(ref matrix_path) = args.matrix {
        linked::matrices::load_custom_file(matrix_path)?;
    }
    if args.model.split('+').next() == Some("CUSTOM") && !linked::matrices::has_custom_table() {
        return Err("--model CUSTOM requires --matrix <PAML_DAT_FILE>".into());
    }
    if args.guided && (!linked::protein(&args.model) || args.search != "SPR" || args.nj_only) {
        return Err("--guided requires explicit protein model and --search SPR".into());
    }
    if (args.proportional || args.merge_partitions || args.gcf) && args.model != "PARTITIONED" {
        return Err(
            "--proportional, --merge-partitions, and --gcf require --model PARTITIONED".into(),
        );
    }
    if args.support == "tbe" && args.bootstrap == 0 {
        return Err("--support tbe requires --bootstrap N (N >= 1)".into());
    }
    if args.evaluate && args.tree.is_none() {
        return Err("--evaluate requires --tree <FILE>".into());
    }
    if args.nj_only && (args.evaluate || args.tree.is_some() || args.test_trees.is_some()) {
        return Err("--nj-only cannot be combined with --tree, --evaluate, or --test-trees".into());
    }
    if !(1..=16).contains(&args.starts)
        || !(1..=1024).contains(&args.threads)
        || args.bootstrap > 100000
        || (args.nj_only && args.bootstrap > 0)
    {
        return Err("invalid starts (1..16), threads (1..1024), or bootstrap options".into());
    }
    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global()?;
    if args.model.starts_with("UNREST") {
        return unrest::run(&args, now);
    }
    if args.model.contains("+PMSF") || args.sitefreq.is_some() {
        return pmsf::run(&args, now);
    }
    if args.model == "PARTITIONED"
        || linked::protein(&args.model)
        || args.model.contains("+R")
        || args.model.starts_with("AUTO-FULL")
        || args.proportional
        || args.scfl
        || args.asr
        || args.tree.is_some()
        || args.evaluate
        || args.test_trees.is_some()
        || args.support != "bootstrap"
        || (args.model.starts_with("AUTO-") && args.datatype.as_deref() == Some("aa"))
    {
        return linked::run(&args, now);
    }
    if args.partitions.is_some() || args.datatype.as_deref() == Some("aa") {
        return Err("incompatible model, datatype or partitions".into());
    }
    let a = Alignment::parse(&fs::read_to_string(&args.input)?)?;
    let prefix = format!("{}.phyrust", args.input);
    let d = a.patterns(0);
    if args.nj_only {
        println!("{}", d.start().newick(&a.names, &Supports::new(), 0));
        return Ok(());
    }
    let spr = args.search == "SPR";
    let selection::Fit {
        tree,
        model: m,
        score,
        name,
        stats: details,
    } = if let Some(seed) = args.seed {
        if args.model.starts_with("AUTO-") {
            selection::fit(&d, &args.model, args.starts, spr)?
        } else {
            let (t, m, score, scores) = ml::search_seeded(&d, &args.model, args.starts, spr, seed);
            let total_sites: usize = d.columns.iter().map(|(_, w)| *w).sum();
            let c = selection::Criteria::new(&args.model, d.n, total_sites, score);
            let mut stats = format!(
                "k={}\nAIC={}\nBIC={}\nstarts={}\nstart_lnL={scores:?}\nsearch={}\nseed={seed}\n",
                c.k,
                c.aic,
                c.bic,
                args.starts,
                if spr { "SPR" } else { "NNI" }
            );
            if let Some(aicc) = c.aicc {
                stats.push_str(&format!("AICc={aicc}\n"));
            }
            selection::Fit {
                tree: t,
                model: m,
                score,
                name: args.model.clone(),
                stats,
            }
        }
    } else {
        selection::fit(&d, &args.model, args.starts, spr)?
    };
    if !score.is_finite() {
        return Err("non-finite likelihood".into());
    }
    let boot: Result<Vec<_>, String> = (1..=args.bootstrap)
        .into_par_iter()
        .map(|i| {
            let (t, _, s, _) = search(&a.patterns(i as u64), &name, args.starts, spr);
            if !s.is_finite() {
                return Err(format!("invalid replicate {i}"));
            }
            Ok((t.newick(&a.names, &Supports::new(), 0), t.splits()))
        })
        .collect();
    let mut support = Supports::new();
    let mut trees = String::new();
    for (nwk, splits) in boot? {
        trees.push_str(&nwk);
        trees.push('\n');
        for split in splits {
            *support.entry(split).or_default() += 1;
        }
    }
    if args.bootstrap > 0 {
        fs::write(format!("{prefix}.boot"), trees)?
    }
    let mut stats = format!(
        "model={}\ntaxa={}\nlnL={score:.10}\ntime={:.3} seconds\nfrequencies={:?}\nrates={:?}\nbootstrap={}\n",
        name,
        d.n,
        now.elapsed().as_secs_f64(),
        m.pi.as_slice(),
        m.rates,
        args.bootstrap
    );
    stats.push_str(&details);
    if let Some(alpha) = m.alpha {
        stats.push_str(&format!("gamma={alpha}\n"))
    }
    if let Some(p) = m.pinv {
        stats.push_str(&format!("pinv={p}\n"))
    }
    if !args.no_signals {
        signal::write(&format!("{prefix}.signals.tsv"), &tree, &d, &a.names)?;
        let failed = linked::write_composition_public(&format!("{prefix}.composition.tsv"), &a, 4)?;
        stats.push_str(&format!("composition_failed={failed}\n"));
    }
    fs::write(format!("{prefix}.stats"), &stats)?;
    fs::write(
        format!("{prefix}.treefile"),
        tree.newick(&a.names, &support, args.bootstrap),
    )?;
    print!("{stats}");
    Ok(())
}
