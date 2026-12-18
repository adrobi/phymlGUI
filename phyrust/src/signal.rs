// Parsimony site concordance factors (Minh et al., 2020).
// The three resolutions are AB|CD, AC|BD, AD|BC, respectively.
use crate::{data::Patterns, tree::Tree};
use rand::{rngs::StdRng, seq::index, Rng, SeedableRng};
use std::{
    collections::HashSet,
    io::{self, BufWriter, Write},
};

fn counts(data: &Patterns, ids: [usize; 4]) -> [usize; 3] {
    let mut votes = [0; 3];
    for (col, w) in &data.columns {
        let states = ids.map(|i| col[i]);
        if !states.iter().all(|b| b.is_power_of_two()) {
            continue;
        }
        let [a, b, c, d] = states;
        if a == b && c == d && a != c {
            votes[0] += w
        } else if a == c && b == d && a != b {
            votes[1] += w
        } else if a == d && b == c && a != b {
            votes[2] += w
        }
    }
    votes
}

pub fn write(path: &str, tree: &Tree, data: &Patterns, names: &[String]) -> io::Result<()> {
    write_with_factors(path, tree, data, names, None, None)
}

pub fn write_with_factors(
    path: &str,
    tree: &Tree,
    data: &Patterns,
    names: &[String],
    scfl: Option<&std::collections::BTreeMap<usize, [f64; 3]>>,
    gcf: Option<&std::collections::BTreeMap<usize, ([f64; 4], usize)>>,
) -> io::Result<()> {
    let mut tsv = BufWriter::new(std::fs::File::create(path)?);
    let mut header = String::from("edge\tlength\tsCF\tsDF1\tsDF2");
    if scfl.is_some() {
        header.push_str("\tsCF_L\tsDF1_L\tsDF2_L");
    }
    if gcf.is_some() {
        header.push_str("\tgCF\tgDF1\tgDF2\tgDFP\tgN");
    }
    header.push_str("\tused\tsampled\tdecisive\tA\tB\tC\tD");
    writeln!(tsv, "{header}")?;
    let escaped: Vec<_> = names
        .iter()
        .map(|name| name.replace('%', "%25").replace(',', "%2C"))
        .collect();
    visit(tree, data, |i, groups, sums, used, sampled, decisive| {
        let e = &tree.edges[i];
        let [a, b, c] = sums.map(|sum| {
            if used == 0 {
                "NA".to_string()
            } else {
                format!("{:.5}", 100. * sum / used as f64)
            }
        });
        let labels = groups
            .iter()
            .map(|g| {
                g.iter()
                    .map(|&j| escaped[j].as_str())
                    .collect::<Vec<_>>()
                    .join(",")
            })
            .collect::<Vec<_>>()
            .join("\t");
        write!(tsv, "{}\t{:.10}\t{a}\t{b}\t{c}", i + 1, e.length)?;
        if let Some(map) = scfl {
            let [la, lb, lc] = map
                .get(&i)
                .map(|vals| vals.map(|v| format!("{v:.5}")))
                .unwrap_or_else(|| ["NA".to_string(), "NA".to_string(), "NA".to_string()]);
            write!(tsv, "\t{la}\t{lb}\t{lc}")?;
        }
        if let Some(gmap) = gcf {
            if let Some(&(vals, gn)) = gmap.get(&i) {
                if gn > 0 {
                    write!(
                        tsv,
                        "\t{:.5}\t{:.5}\t{:.5}\t{:.5}\t{gn}",
                        vals[0], vals[1], vals[2], vals[3]
                    )?;
                } else {
                    write!(tsv, "\tNA\tNA\tNA\tNA\t0")?;
                }
            } else {
                write!(tsv, "\tNA\tNA\tNA\tNA\t0")?;
            }
        }
        writeln!(tsv, "\t{used}\t{sampled}\t{decisive}\t{labels}")?;
        Ok(())
    })?;
    tsv.flush()
}

// Shrink discordance when few quartet/site observations are decisive.
// This is a ranking heuristic, not a probability of branch error.
pub fn conflicts(tree: &Tree, data: &Patterns) -> Vec<f64> {
    let mut result = vec![0.; tree.edges.len()];
    visit(tree, data, |i, _, sums, used, _, decisive| {
        if used > 0 {
            result[i] =
                (sums[1] + sums[2]) / used as f64 * decisive as f64 / (decisive as f64 + 4.);
        }
        Ok(())
    })
    .expect("in-memory visitor");
    result
}

fn visit(
    tree: &Tree,
    data: &Patterns,
    mut emit: impl FnMut(usize, &[Vec<usize>], [f64; 3], usize, usize, usize) -> io::Result<()>,
) -> io::Result<()> {
    let mut links = vec![Vec::new(); 2 * tree.n - 2];
    for e in &tree.edges {
        let [a, b] = e.ends;
        links[a].push(b);
        links[b].push(a);
    }
    for (i, e) in tree.edges.iter().enumerate() {
        let [u, v] = e.ends;
        if u < tree.n || v < tree.n {
            continue;
        }
        let mut groups = Vec::new();
        for (node, parent) in [(u, v), (v, u)] {
            for &child in links[node].iter().filter(|&&c| c != parent) {
                let mut ids = Vec::new();
                let mut stack = vec![(child, node)];
                while let Some((x, p)) = stack.pop() {
                    if x < tree.n {
                        ids.push(x);
                    } else {
                        for &v in &links[x] {
                            if v != p {
                                stack.push((v, x));
                            }
                        }
                    }
                }
                ids.sort_unstable();
                groups.push(ids);
            }
        }
        let quartets = sample_quartets(&groups, i);
        let mut sums = [0.; 3];
        let (mut used, mut decisive) = (0, 0);
        for ids in quartets.iter().copied() {
            let votes = counts(data, ids);
            let total = votes.iter().sum::<usize>();
            if total == 0 {
                continue;
            }
            used += 1;
            decisive += total;
            for j in 0..3 {
                sums[j] += votes[j] as f64 / total as f64;
            }
        }
        emit(i, &groups, sums, used, quartets.len(), decisive)?;
    }
    Ok(())
}

pub(crate) fn sample_quartets_from_groups(
    groups: &[Vec<usize>],
    edge_index: usize,
) -> Vec<[usize; 4]> {
    sample_quartets(groups, edge_index)
}

fn sample_quartets(groups: &[Vec<usize>], edge_index: usize) -> Vec<[usize; 4]> {
    let mut rng = StdRng::seed_from_u64(edge_index as u64);
    if let Some(size) = groups
        .iter()
        .map(Vec::len)
        .try_fold(1usize, usize::checked_mul)
    {
        let sample = if size <= 100 {
            (0..size).collect::<Vec<_>>()
        } else {
            index::sample(&mut rng, size, 100).into_vec()
        };
        return sample
            .into_iter()
            .map(|mut k| {
                std::array::from_fn(|j| {
                    let g = &groups[j];
                    let id = g[k % g.len()];
                    k /= g.len();
                    id
                })
            })
            .collect();
    }
    // Product overflows usize: draw distinct quartets directly from each group.
    let mut seen = HashSet::with_capacity(100);
    let mut out = Vec::with_capacity(100);
    while out.len() < 100 {
        let ids = std::array::from_fn(|j| {
            let g = &groups[j];
            g[rng.gen_range(0..g.len())]
        });
        if seen.insert(ids) {
            out.push(ids);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quartet_sampling_handles_small_medium_and_huge_products() {
        let small = [vec![0, 1], vec![2, 3], vec![4], vec![5, 6]];
        let exact = sample_quartets(&small, 0);
        assert_eq!(exact.len(), 8);
        assert_eq!(exact.iter().collect::<HashSet<_>>().len(), 8);

        let medium = [
            (0..10).collect(),
            (10..20).collect(),
            (20..30).collect(),
            (30..40).collect(),
        ];
        let sampled = sample_quartets(&medium, 3);
        assert_eq!(sampled.len(), 100);
        assert_eq!(sampled.iter().collect::<HashSet<_>>().len(), 100);
        assert_eq!(sampled, sample_quartets(&medium, 3));

        // 70_000^4 = 2.4e19 > u64::MAX, exercising the overflow-safe branch.
        let huge = [
            (0..70_000).collect(),
            (70_000..140_000).collect(),
            (140_000..210_000).collect(),
            (210_000..280_000).collect(),
        ];
        let drawn = sample_quartets(&huge, 5);
        assert_eq!(drawn.len(), 100);
        assert_eq!(drawn.iter().collect::<HashSet<_>>().len(), 100);
        assert_eq!(drawn, sample_quartets(&huge, 5));
        assert!(drawn
            .iter()
            .all(|q| q[0] < 70_000 && q[1] < 140_000 && q[2] < 210_000 && q[3] < 280_000));
    }
}
