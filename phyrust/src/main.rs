mod data;
mod linked;
mod ml;
mod selection;
mod signal;
mod simd;
#[cfg(test)]
mod tests;
mod tree;

use clap::Parser;
use data::Alignment;
use ml::search;
use rayon::prelude::*;
use std::{fs, time::Instant};
use tree::Supports;

#[derive(Parser)]
#[command(
    version,
    about = "PhyRust experimental DNA/protein ML search (NJ, multiple starts, NNI and optional SPR)"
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
    #[arg(long)]
    nj_only: bool,
    /// Protein SPR: prioritize ambiguous/conflicting edges and stop converged starts early.
    /// Use --starts to set the maximum number of starts.
    #[arg(long)]
    guided: bool,
    /// Skip writing the quartet site concordance report (.phyrust.signals.tsv).
    #[arg(long)]
    no_signals: bool,
}

fn parse_model(value: &str) -> Result<String, String> {
    if linked::protein(value) {
        return linked::canonical(value);
    }
    if matches!(value, "PARTITIONED" | "AUTO-BIC" | "AUTO-AIC" | "AUTO-AICc") {
        return Ok(value.to_string());
    }
    let base = value.split('+').next().unwrap();
    if matches!(base, "JC69" | "K80" | "HKY85" | "GTR" | "F81" | "TN93")
        && matches!(&value[base.len()..], "" | "+I" | "+G4" | "+I+G4")
    {
        Ok(value.to_owned())
    } else {
        Err("expected AUTO-AIC, AUTO-AICc, AUTO-BIC, or JC69, K80, HKY85, F81, TN93 or GTR with optional +I, +G4 or +I+G4, or LGWAG, LG, WAG, POISSON with optional +F, +I, +G4, or PARTITIONED".into())
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = Args::parse();
    let now = Instant::now();
    if args.guided && (!linked::protein(&args.model) || args.search != "SPR" || args.nj_only) {
        return Err("--guided requires explicit protein model and --search SPR".into());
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
    if args.model == "PARTITIONED"
        || linked::protein(&args.model)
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
    } = selection::fit(&d, &args.model, args.starts, spr)?;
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
    let mut stats=format!("model={}\ntaxa={}\nlnL={score:.10}\ntime={:.3} seconds\nfrequencies={:?}\nrates={:?}\nbootstrap={}\n",name,d.n,now.elapsed().as_secs_f64(),m.pi.as_slice(),m.rates,args.bootstrap);
    stats.push_str(&details);
    if let Some(alpha) = m.alpha {
        stats.push_str(&format!("gamma={alpha}\n"))
    }
    if let Some(p) = m.pinv {
        stats.push_str(&format!("pinv={p}\n"))
    }
    if !args.no_signals {
        signal::write(&format!("{prefix}.signals.tsv"), &tree, &d, &a.names)?;
    }
    fs::write(format!("{prefix}.stats"), &stats)?;
    fs::write(
        format!("{prefix}.treefile"),
        tree.newick(&a.names, &support, args.bootstrap),
    )?;
    print!("{stats}");
    Ok(())
}
