use crate::tree::Tree;
use rand::{rngs::StdRng, Rng, SeedableRng};
use std::collections::{BTreeMap, HashSet};

pub struct Alignment {
    pub names: Vec<String>,
    pub(crate) rows: Vec<Vec<u32>>,
}

#[derive(Clone)]
pub struct Patterns {
    pub columns: Vec<(Vec<u32>, usize)>,
    pub n: usize,
}

fn mask(c: char) -> Result<u32, String> {
    Ok(match c.to_ascii_uppercase() {
        'A' => 1,
        'C' => 2,
        'G' => 4,
        'T' | 'U' => 8,
        'R' => 5,
        'Y' => 10,
        'S' => 6,
        'W' => 9,
        'K' => 12,
        'M' => 3,
        'B' => 14,
        'D' => 13,
        'H' => 11,
        'V' => 7,
        'N' | '?' | '-' | '.' => 15,
        _ => return Err(format!("invalid nucleotide: {c}")),
    })
}

pub const AMINO: &str = "ARNDCQEGHILKMFPSTWYV";
fn protein_mask(c: char) -> Result<u32, String> {
    let c = c.to_ascii_uppercase();
    let choices = match c {
        'B' => "DN",
        'Z' => "EQ",
        'J' => "IL",
        'X' | '-' | '?' | '.' => AMINO,
        _ => {
            return AMINO
                .find(c)
                .map(|i| 1 << i)
                .ok_or_else(|| format!("invalid amino acid: {c}"))
        }
    };
    Ok(choices
        .chars()
        .fold(0, |bits, x| bits | 1 << AMINO.find(x).unwrap()))
}

impl Alignment {
    pub fn parse(text: &str) -> Result<Self, String> {
        Self::read(text, false)
    }
    pub fn read(text: &str, protein: bool) -> Result<Self, String> {
        let mut lines = text
            .trim_start_matches('\u{feff}')
            .lines()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .peekable();
        let mut names = vec![];
        let mut seq: Vec<String> = vec![];
        let expected;
        if lines.peek().is_some_and(|s| s.starts_with('>')) {
            for s in lines {
                if let Some(h) = s.strip_prefix('>') {
                    names.push(h.split_whitespace().next().ok_or("empty name")?.to_owned());
                    seq.push(String::new());
                } else {
                    seq.last_mut().unwrap().extend(s.split_whitespace());
                }
            }
            expected = seq[0].len();
        } else {
            let fields = lines
                .next()
                .ok_or("empty alignment")?
                .split_whitespace()
                .map(str::parse::<usize>)
                .collect::<Result<Vec<_>, _>>()
                .map_err(|_| "invalid PHYLIP header")?;
            let [n, l] = fields[..] else {
                return Err("expected taxa and sites".into());
            };
            if n < 4 {
                return Err("need at least four taxa".into());
            }
            expected = l;
            for _ in 0..n {
                let mut words = lines
                    .next()
                    .ok_or("incomplete PHYLIP block")?
                    .split_whitespace();
                names.push(words.next().unwrap().to_owned());
                seq.push(words.collect());
            }
            for (i, s) in lines.enumerate() {
                seq[i % n].extend(s.split_whitespace());
            }
        }
        if names.len() < 4 || expected == 0 || seq.iter().any(|s| s.len() != expected) {
            return Err("need >=4 taxa with equal, nonzero lengths".into());
        }
        if names.iter().collect::<HashSet<_>>().len() != names.len() {
            return Err("duplicate taxon".into());
        }
        let rows = seq
            .iter()
            .map(|s| {
                s.chars()
                    .map(if protein { protein_mask } else { mask })
                    .collect()
            })
            .collect::<Result<Vec<Vec<_>>, _>>()?;
        if rows.iter().any(|r| {
            r.iter()
                .all(|&b| b == if protein { (1 << 20) - 1 } else { 15 })
        }) {
            return Err("taxon has no observations".into());
        }
        Ok(Self { names, rows })
    }
    pub fn patterns(&self, rep: u64) -> Patterns {
        let mut rng = StdRng::seed_from_u64(rep);
        let mut counts = BTreeMap::new();
        let sites = self.rows[0].len();
        for i in 0..sites {
            let j = if rep == 0 { i } else { rng.gen_range(0..sites) };
            *counts
                .entry(self.rows.iter().map(|r| r[j]).collect())
                .or_insert(0) += 1;
        }
        Patterns {
            columns: counts.into_iter().collect(),
            n: self.rows.len(),
        }
    }
    pub fn pattern_map(&self) -> (Patterns, Vec<usize>) {
        let mut counts: BTreeMap<Vec<u32>, usize> = BTreeMap::new();
        let sites = self.rows[0].len();
        let mut raw_cols: Vec<Vec<u32>> = Vec::with_capacity(sites);
        for i in 0..sites {
            let col: Vec<u32> = self.rows.iter().map(|r| r[i]).collect();
            *counts.entry(col.clone()).or_insert(0) += 1;
            raw_cols.push(col);
        }
        let mut index_of: BTreeMap<Vec<u32>, usize> = BTreeMap::new();
        let mut columns = Vec::with_capacity(counts.len());
        for (idx, (col, w)) in counts.into_iter().enumerate() {
            index_of.insert(col.clone(), idx);
            columns.push((col, w));
        }
        let site_to_pattern: Vec<usize> = raw_cols.iter().map(|c| index_of[c]).collect();
        (
            Patterns {
                columns,
                n: self.rows.len(),
            },
            site_to_pattern,
        )
    }
}

impl Patterns {
    pub fn start(&self) -> Tree {
        self.start_states(4)
    }
    pub fn start_states(&self, states: usize) -> Tree {
        // Contiguous byte rows for unambiguous observations. Keep exact
        // pattern multiplicities; use pairwise deletion on ambiguous data.
        if self.n >= 256
            && self
                .columns
                .iter()
                .all(|(c, _)| c.iter().all(|x| x.is_power_of_two()))
        {
            use rayon::prelude::*;
            let sites: usize = self.columns.iter().map(|x| x.1).sum();
            if sites > 0 && sites <= self.columns.len().saturating_mul(2) {
                let rows: Vec<Vec<u8>> = (0..self.n)
                    .map(|i| {
                        let mut row = Vec::with_capacity(sites);
                        for (c, w) in &self.columns {
                            row.extend(std::iter::repeat_n(c[i].trailing_zeros() as u8, *w));
                        }
                        row
                    })
                    .collect();
                let ceiling = 1. - 1. / states as f64;
                let mut dist: Vec<Vec<f64>> = (0..self.n)
                    .into_par_iter()
                    .map(|i| {
                        let mut row = vec![0.; self.n];
                        for j in 0..i {
                            let diff: usize = rows[i]
                                .iter()
                                .zip(&rows[j])
                                .map(|(x, y)| usize::from(x != y))
                                .sum();
                            row[j] = -ceiling
                                * (1. - (diff as f64 / sites as f64) / ceiling).max(1e-6).ln();
                        }
                        row
                    })
                    .collect();
                for i in 0..self.n {
                    for j in 0..i {
                        dist[j][i] = dist[i][j];
                    }
                }
                return Tree::nj(dist);
            }
        }
        let mut dist = vec![vec![0.; self.n]; self.n];
        for i in 0..self.n {
            for j in 0..i {
                let (mut diff, mut total) = (0, 0);
                for (col, w) in &self.columns {
                    if col[i].is_power_of_two() && col[j].is_power_of_two() {
                        total += w;
                        if col[i] != col[j] {
                            diff += w;
                        }
                    }
                }
                // Saturated or missing pairs get a finite upper bound for initialization.
                let ceiling = 1. - 1. / states as f64;
                let p = if total == 0 {
                    ceiling
                } else {
                    diff as f64 / total as f64
                };
                let d = -ceiling * (1. - p / ceiling).max(1e-6).ln();
                dist[i][j] = d;
                dist[j][i] = d;
            }
        }
        Tree::nj(dist)
    }
}

#[test]
fn byte_distances_keep_pattern_weights() {
    let n = 256;
    let columns: Vec<_> = (0..23)
        .map(|j| {
            (
                (0..n)
                    .map(|i| 1_u32 << ((i * 7 + j * (i + 3) + i / (j + 1)) % 20))
                    .collect::<Vec<_>>(),
                1 + j % 3,
            )
        })
        .collect();
    let data = Patterns { columns, n };
    let mut dist = vec![vec![0.; n]; n];
    for i in 0..n {
        for j in 0..i {
            let diff: usize = data
                .columns
                .iter()
                .filter(|(col, _)| col[i] != col[j])
                .map(|(_, w)| w)
                .sum();
            let sites: usize = data.columns.iter().map(|(_, w)| w).sum();
            let d = -0.95 * (1. - (diff as f64 / sites as f64) / 0.95).max(1e-6).ln();
            dist[i][j] = d;
            dist[j][i] = d;
        }
    }
    let expected = Tree::nj(dist);
    let actual = data.start_states(20);
    for (x, y) in actual.edges.iter().zip(&expected.edges) {
        assert_eq!((x.ends, x.length), (y.ends, y.length));
    }
}
