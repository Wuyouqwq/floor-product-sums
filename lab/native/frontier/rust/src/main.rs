use std::cmp::Ordering;
use std::env;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};
use std::sync::{Arc, mpsc};
use std::thread;
use std::time::Instant;

#[derive(Clone, Debug)]
struct Config {
    m_max: u32,
    d_max: u32,
    threads: usize,
    seed: u64,
    random_motifs: u32,
    anneal_chains: u32,
    anneal_steps: u32,
    structured: bool,
    exact_alphabets: bool,
    structured_q_factor: f64,
    cost_min: u32,
    out_dir: PathBuf,
}

#[derive(Clone, Debug)]
struct Witness {
    score: u32,
    parts: Vec<u16>,
    method: &'static str,
}

#[derive(Debug)]
struct DenResult {
    d: u32,
    by_l: Vec<Option<Witness>>,
    structured_states: u64,
    exact_small_states: u64,
    random_states: u64,
    anneal_moves: u64,
    anneal_accepts: u64,
}

#[derive(Clone, Debug)]
struct Candidate {
    d: u32,
    l: u32,
    witness: Witness,
}

#[derive(Clone, Debug)]
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed ^ 0x9E37_79B9_7F4A_7C15)
    }

    #[inline]
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    #[inline]
    fn range_usize(&mut self, lo: usize, hi_exclusive: usize) -> usize {
        debug_assert!(lo < hi_exclusive);
        lo + (self.next_u64() as usize % (hi_exclusive - lo))
    }

    #[inline]
    fn range_u16(&mut self, lo: u16, hi_inclusive: u16) -> u16 {
        debug_assert!(lo <= hi_inclusive);
        lo + (self.next_u64() % u64::from(hi_inclusive - lo + 1)) as u16
    }
}

fn usage() -> ! {
    eprintln!(
        "Usage: floor_frontier_search [--m-max 500] [--d-max 196] [--threads 20] \
         [--seed 20260819] [--random-motifs 50000] [--anneal-chains 512] \
         [--anneal-steps 256] [--structured 1] [--exact-alphabets 1] \
         [--structured-q-factor 4] [--cost-min 0] [--out DIR]"
    );
    std::process::exit(2);
}

fn default_output_dir() -> PathBuf {
    if let Some(run_dir) = env::var_os("MATH_AI_RUN_DIR") {
        PathBuf::from(run_dir)
    } else if let Some(project_root) = env::var_os("MATH_AI_PROJECT_ROOT") {
        PathBuf::from(project_root)
            .join("runs")
            .join("manual")
            .join("frontier")
    } else {
        PathBuf::from("runs").join("manual").join("frontier")
    }
}

fn parse_config() -> Config {
    let mut cfg = Config {
        m_max: 500,
        d_max: 196,
        threads: thread::available_parallelism().map_or(1, usize::from),
        seed: 20_260_819,
        random_motifs: 50_000,
        anneal_chains: 512,
        anneal_steps: 256,
        structured: true,
        exact_alphabets: true,
        structured_q_factor: 4.0,
        cost_min: 0,
        out_dir: default_output_dir(),
    };
    let args: Vec<String> = env::args().collect();
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--help" || args[i] == "-h" {
            usage();
        }
        if i + 1 >= args.len() {
            usage();
        }
        let value = &args[i + 1];
        match args[i].as_str() {
            "--m-max" => cfg.m_max = value.parse().unwrap_or_else(|_| usage()),
            "--d-max" => cfg.d_max = value.parse().unwrap_or_else(|_| usage()),
            "--threads" => cfg.threads = value.parse().unwrap_or_else(|_| usage()),
            "--seed" => cfg.seed = value.parse().unwrap_or_else(|_| usage()),
            "--random-motifs" => cfg.random_motifs = value.parse().unwrap_or_else(|_| usage()),
            "--anneal-chains" => cfg.anneal_chains = value.parse().unwrap_or_else(|_| usage()),
            "--anneal-steps" => cfg.anneal_steps = value.parse().unwrap_or_else(|_| usage()),
            "--structured" => cfg.structured = parse_bool(value),
            "--exact-alphabets" => cfg.exact_alphabets = parse_bool(value),
            "--structured-q-factor" => {
                cfg.structured_q_factor = value.parse().unwrap_or_else(|_| usage())
            }
            "--cost-min" => cfg.cost_min = value.parse().unwrap_or_else(|_| usage()),
            "--out" => cfg.out_dir = PathBuf::from(value),
            _ => usage(),
        }
        i += 2;
    }
    if cfg.m_max == 0
        || cfg.d_max == 0
        || cfg.threads == 0
        || !cfg.structured_q_factor.is_finite()
        || cfg.structured_q_factor < 1.0
    {
        usage();
    }
    if triangular_budget(cfg.m_max) > u32::from(u16::MAX) {
        eprintln!("--m-max exceeds the searcher's u16 support-count limit");
        usage();
    }
    cfg
}

fn parse_bool(value: &str) -> bool {
    match value {
        "1" | "true" | "yes" => true,
        "0" | "false" | "no" => false,
        _ => usage(),
    }
}

#[inline]
fn isqrt_ceil(n: u32) -> u32 {
    let mut r = (n as f64).sqrt() as u32;
    while r.saturating_mul(r) < n {
        r += 1;
    }
    while r > 0 && (r - 1).saturating_mul(r - 1) >= n {
        r -= 1;
    }
    r
}

fn triangular_budget(m_max: u32) -> u32 {
    let mut k = 1_u32;
    while u64::from(k) * u64::from(k - 1) / 2 < u64::from(m_max) {
        k += 1;
    }
    k
}

#[inline]
fn score_parts(parts: &[u16], d: u32) -> u32 {
    let mut score = 0_u32;
    for i in 0..parts.len() {
        for j in (i + 1)..parts.len() {
            score += u32::from(parts[i]) * u32::from(parts[j]) / d;
        }
    }
    score
}

#[inline]
fn score_levels(levels: &[(u16, u16)], d: u32) -> u32 {
    let mut score = 0_u32;
    for i in 0..levels.len() {
        let (q, c) = levels[i];
        let c32 = u32::from(c);
        score += (u32::from(q) * u32::from(q) / d) * c32 * (c32 - 1) / 2;
        for &(p, e) in &levels[(i + 1)..] {
            score += (u32::from(q) * u32::from(p) / d) * c32 * u32::from(e);
        }
    }
    score
}

fn expand_levels(levels: &[(u16, u16)]) -> Vec<u16> {
    let mut parts = Vec::new();
    for &(q, c) in levels {
        parts.extend(std::iter::repeat_n(q, usize::from(c)));
    }
    parts.sort_unstable_by(|a, b| b.cmp(a));
    parts
}

fn expand_counts(values: &[u16], counts: &[u16], support: u16) -> Vec<u16> {
    let mut parts = Vec::with_capacity(usize::from(support));
    for (&value, &count) in values.iter().zip(counts) {
        parts.extend(std::iter::repeat_n(value, usize::from(count)));
    }
    parts
}

fn expanded_candidate_is_better(
    old: Option<&Witness>,
    score: u32,
    support: u16,
    values: &[u16],
    counts: &[u16],
) -> bool {
    let Some(old) = old else {
        return true;
    };
    if score != old.score {
        return score > old.score;
    }
    if usize::from(support) != old.parts.len() {
        return usize::from(support) < old.parts.len();
    }
    let mut old_index = 0;
    for (&value, &count) in values.iter().zip(counts) {
        for _ in 0..count {
            match value.cmp(&old.parts[old_index]) {
                Ordering::Less => return true,
                Ordering::Greater => return false,
                Ordering::Equal => old_index += 1,
            }
        }
    }
    false
}

#[inline]
fn update_best(
    by_l: &mut [Option<Witness>],
    l: u32,
    score: u32,
    parts: Vec<u16>,
    method: &'static str,
) -> bool {
    let slot = &mut by_l[l as usize];
    let improve = slot.as_ref().is_none_or(|w| {
        score > w.score
            || (score == w.score
                && (parts.len() < w.parts.len()
                    || (parts.len() == w.parts.len() && parts < w.parts)))
    });
    if improve {
        *slot = Some(Witness {
            score,
            parts,
            method,
        });
    }
    improve
}

fn seed_regressions(d: u32, l_max: u32, by_l: &mut [Option<Witness>]) {
    // Regression anchors from the established M<=100 table and independent
    // parallel outlier searches. They prevent later stochastic runs from
    // losing valid constructions; provenance is reported separately.
    const SEEDS: &[(u32, &[u16])] = &[
        (6, &[4, 3, 3, 2]),
        (5, &[5, 5, 5, 3, 2]),
        (20, &[8, 8, 5, 5, 5, 5, 4]),
        (6, &[6, 6, 4, 3, 3, 2]),
        (36, &[12, 12, 12, 9, 9, 4]),
        (36, &[12, 12, 12, 9, 9, 9, 9, 4]),
        (12, &[6, 6, 6, 6, 6, 4, 4, 3]),
        (12, &[6, 6, 6, 6, 6, 6, 4, 4, 4, 3]),
        // Independent outlier-search anchors supplied by the parallel pattern search.
        (36, &[12, 12, 12, 12, 12, 12, 12, 9, 9, 4]),
        (36, &[12, 12, 12, 12, 12, 12, 12, 12, 9, 9, 9, 8]),
        (
            180,
            &[
                30, 30, 30, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 12,
            ],
        ),
        (
            36,
            &[
                12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 9, 9, 4,
            ],
        ),
        (
            36,
            &[
                12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 9, 9, 9, 9, 4,
            ],
        ),
        (80, &[20, 20, 20, 20, 20, 16, 16, 16, 16, 5]),
        (36, &[12, 12, 12, 12, 12, 12, 12, 12, 12, 9, 9, 9, 9, 4]),
        (5, &[5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 3, 2]),
        (
            12,
            &[
                6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 4, 4, 4, 3,
            ],
        ),
        (
            12,
            &[
                6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 4, 3,
            ],
        ),
        (
            12,
            &[
                6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 4, 4, 4, 4, 3,
            ],
        ),
    ];
    for &(sd, parts) in SEEDS {
        if sd != d {
            continue;
        }
        let l: u32 = parts.iter().map(|&q| u32::from(q)).sum();
        if l <= l_max {
            update_best(
                by_l,
                l,
                score_parts(parts, d),
                parts.to_vec(),
                "regression_seed",
            );
        }
    }
}

struct ExactAlphabetContext<'a> {
    d: u32,
    l_max: u32,
    r_max: u16,
    values: Vec<u16>,
    counts: Vec<u16>,
    by_l: &'a mut [Option<Witness>],
    states: u64,
}

impl ExactAlphabetContext<'_> {
    fn dfs(&mut self, index: usize, smallest_higher: u16, l: u32, support: u16, score: u32) {
        if index == self.values.len() {
            if support >= 2 {
                self.states += 1;
                let improve = expanded_candidate_is_better(
                    self.by_l[l as usize].as_ref(),
                    score,
                    support,
                    &self.values,
                    &self.counts,
                );
                if improve {
                    self.by_l[l as usize] = Some(Witness {
                        score,
                        parts: expand_counts(&self.values, &self.counts, support),
                        method: "exact_alphabet",
                    });
                }
            }
            return;
        }
        let q = self.values[index];
        let max_count =
            max_count_within_budget(u32::from(self.r_max - support), self.l_max - l, q) as u16;
        let cross_unit: u32 = (0..index)
            .map(|higher| {
                u32::from(self.counts[higher])
                    * (u32::from(self.values[higher]) * u32::from(q) / self.d)
            })
            .sum();
        for count in 0..=max_count {
            if count >= 2 && u32::from(q) * u32::from(q) < self.d {
                continue;
            }
            if count == 1
                && smallest_higher > 0
                && u32::from(q) * u32::from(smallest_higher) < self.d
            {
                continue;
            }
            self.counts[index] = count;
            let count32 = u32::from(count);
            let within =
                (u32::from(q) * u32::from(q) / self.d) * count32 * count32.saturating_sub(1) / 2;
            let next_smallest = if count > 0 { q } else { smallest_higher };
            self.dfs(
                index + 1,
                next_smallest,
                l + u32::from(q) * count32,
                support + count,
                score + count32 * cross_unit + within,
            );
        }
        self.counts[index] = 0;
    }
}

#[inline]
fn max_count_within_budget(remaining_support: u32, remaining_l: u32, part: u16) -> u32 {
    debug_assert!(part > 0);
    remaining_support.min(remaining_l / u32::from(part))
}

fn two_level_count_bounds(
    r_max: u16,
    ca: u16,
    base: u32,
    b: u16,
    l_min: u32,
    l_max: u32,
    d: u32,
) -> Option<(u16, u16)> {
    debug_assert!(b > 0);
    let part = u32::from(b);
    let remaining_support = u32::from(r_max.checked_sub(ca)?);
    let remaining_l = l_max.checked_sub(base)?;
    let cb_max = max_count_within_budget(remaining_support, remaining_l, b);
    let cb_min = if base >= l_min {
        1
    } else {
        (l_min - base).div_ceil(part).max(1)
    };
    let cb_end = if u64::from(b) * u64::from(b) < u64::from(d) {
        cb_max.min(1)
    } else {
        cb_max
    };
    if cb_min > cb_end {
        return None;
    }
    Some((cb_min as u16, cb_end as u16))
}

fn balanced_parts(l: usize, r: usize) -> Option<Vec<u16>> {
    if r == 0 || l < r {
        return None;
    }
    let base = u16::try_from(l / r).ok()?;
    let mut parts = vec![base; r];
    for part in parts.iter_mut().take(l % r) {
        *part = part.checked_add(1)?;
    }
    Some(parts)
}

fn exact_alphabet(
    d: u32,
    values: &[u16],
    l_max: u32,
    r_max: u16,
    by_l: &mut [Option<Witness>],
) -> u64 {
    let mut values = values.to_vec();
    values.sort_unstable_by(|a, b| b.cmp(a));
    values.dedup();
    let value_count = values.len();
    let mut context = ExactAlphabetContext {
        d,
        l_max,
        r_max,
        values,
        counts: vec![0; value_count],
        by_l,
        states: 0,
    };
    context.dfs(0, 0, 0, 0, 0);
    context.states
}

fn exact_alphabet_values(d: u32) -> Option<&'static [u16]> {
    match d {
        5 => Some(&[1, 2, 3, 4, 5]),
        6 => Some(&[1, 2, 3, 4, 5, 6]),
        12 => Some(&[1, 2, 3, 4, 5, 6]),
        16 => Some(&[3, 4, 6, 8]),
        20 => Some(&[4, 5, 8]),
        36 => Some(&[4, 8, 9, 12]),
        45 => Some(&[4, 12, 15]),
        80 => Some(&[5, 10, 16, 20]),
        147 => Some(&[11, 14, 15, 21]),
        180 => Some(&[12, 19, 30]),
        272 => Some(&[11, 25, 33]),
        288 => Some(&[17, 24]),
        379 => Some(&[13, 30, 39]),
        _ => None,
    }
}

fn search_denominator(cfg: &Config, d: u32, t_max: u32) -> DenResult {
    let root = isqrt_ceil(d);
    let l_max = ((t_max as f64) * (d as f64).sqrt()).floor() as u32;
    let l_min = ((cfg.cost_min as f64) * (d as f64).sqrt()).ceil() as u32;
    let r_max = t_max as usize;
    let q_cap = ((cfg.structured_q_factor * (d as f64).sqrt()).ceil() as u32)
        .min(l_max.saturating_sub(1))
        .min(u32::from(u16::MAX))
        .max(1) as u16;
    let mut by_l: Vec<Option<Witness>> = vec![None; l_max as usize + 1];
    let mut structured_states = 0_u64;

    // Exhaustive homogeneous and two-level search under q <= 4*ceil(sqrt(d)).
    // The cap is a heuristic search bias, not a theorem.
    if cfg.structured {
        let smallest_part = root.min(u32::from(u16::MAX)) as u16;
        for a in smallest_part..=q_cap {
            for ca in 2..=r_max as u16 {
                let l = u32::from(a) * u32::from(ca);
                if l > l_max {
                    break;
                }
                if l < l_min {
                    continue;
                }
                structured_states += 1;
                let levels = [(a, ca)];
                let s = score_levels(&levels, d);
                if by_l[l as usize].as_ref().is_none_or(|w| s > w.score) {
                    update_best(&mut by_l, l, s, expand_levels(&levels), "homogeneous");
                }
            }
            for b in 1..a {
                if u32::from(a) * u32::from(b) < d {
                    continue;
                }
                for ca in 1..r_max as u16 {
                    let base = u32::from(a) * u32::from(ca);
                    if base + u32::from(b) > l_max {
                        break;
                    }
                    let Some((cb_min, cb_end)) =
                        two_level_count_bounds(r_max as u16, ca, base, b, l_min, l_max, d)
                    else {
                        continue;
                    };
                    for cb in cb_min..=cb_end {
                        structured_states += 1;
                        let l = base + u32::from(b) * u32::from(cb);
                        let levels = [(a, ca), (b, cb)];
                        let s = score_levels(&levels, d);
                        if by_l[l as usize].as_ref().is_none_or(|w| s > w.score) {
                            update_best(&mut by_l, l, s, expand_levels(&levels), "two_level");
                        }
                    }
                }
            }
        }
    }

    seed_regressions(d, l_max, &mut by_l);

    // Deterministic exhaustive count-vector search for the small alphabets that
    // repeatedly generate non-classical frontier families.  Completeness of the
    // positive core (the two smallest parts have product >= d) prunes almost all
    // low-value multiplicities while preserving a max-score representative.
    let exact_small_states = if cfg.exact_alphabets {
        exact_alphabet_values(d).map_or(0, |values| {
            exact_alphabet(d, values, l_max, r_max as u16, &mut by_l)
        })
    } else {
        0
    };

    // Cheap random 3/4-level motif generation. Scoring is O(k^2), k<=4.
    let mut rng = Rng::new(cfg.seed ^ (u64::from(d) * 0xD6E8_FEB8_6659_FD93));
    let random_q_cap = (3 * root)
        .min(l_max.saturating_sub(1))
        .min(u32::from(u16::MAX))
        .max(2) as u16;
    let mut random_states = 0_u64;
    for _ in 0..cfg.random_motifs {
        let k = if rng.next_u64() & 3 == 0 { 4 } else { 3 };
        let mut values = Vec::<u16>::with_capacity(k);
        for _ in 0..k {
            values.push(rng.range_u16(1, random_q_cap));
        }
        values.sort_unstable_by(|a, b| b.cmp(a));
        values.dedup();
        if values.len() < 3 {
            continue;
        }
        values.truncate(k);
        let mut remaining = r_max as u16;
        let mut levels = Vec::with_capacity(values.len());
        for (idx, &q) in values.iter().enumerate() {
            let left = (values.len() - idx - 1) as u16;
            if remaining <= left {
                break;
            }
            let max_c = remaining - left;
            let c = if idx + 1 == values.len() {
                rng.range_u16(1, max_c.min(8))
            } else if idx == 0 {
                rng.range_u16(1, max_c)
            } else {
                rng.range_u16(1, max_c.min(10))
            };
            levels.push((q, c));
            remaining -= c;
        }
        if levels.len() < 3 {
            continue;
        }
        let l: u32 = levels
            .iter()
            .map(|&(q, c)| u32::from(q) * u32::from(c))
            .sum();
        if l > l_max || l < l_min.max(2) {
            continue;
        }
        random_states += 1;
        let s = score_levels(&levels, d);
        if by_l[l as usize].as_ref().is_none_or(|w| s > w.score) {
            update_best(&mut by_l, l, s, expand_levels(&levels), "random_k_level");
        }
    }

    // Fixed-numerator simulated annealing. Transfer moves preserve exact cost,
    // and occasional split/merge moves change support while preserving cost.
    let populated_l: Vec<usize> = (2..=l_max as usize)
        .filter(|&l| by_l[l].is_some())
        .collect();
    let mut anneal_moves = 0_u64;
    let mut anneal_accepts = 0_u64;
    if !populated_l.is_empty() {
        for chain in 0..cfg.anneal_chains {
            let l_idx = rng.range_usize(0, populated_l.len());
            let l = populated_l[l_idx];
            let mut state = by_l[l].as_ref().unwrap().parts.clone();
            let mut score = score_parts(&state, d);
            // Every eighth chain begins at a balanced composition with a random
            // support; this reduces dependence on the two-level seed landscape.
            if chain % 8 == 7 {
                let max_r = r_max.min(l / 1).max(2);
                let min_r = l.div_ceil(usize::from(u16::MAX)).max(2);
                if min_r <= max_r {
                    let r = rng.range_usize(min_r, max_r + 1);
                    if let Some(balanced) = balanced_parts(l, r) {
                        state = balanced;
                        score = score_parts(&state, d);
                    }
                }
            }
            for step in 0..cfg.anneal_steps {
                anneal_moves += 1;
                let old_state = state.clone();
                let old_score = score;
                let move_kind = rng.next_u64() % 10;
                let mutated = if move_kind < 8 && state.len() >= 2 {
                    let i = rng.range_usize(0, state.len());
                    let mut j = rng.range_usize(0, state.len() - 1);
                    if j >= i {
                        j += 1;
                    }
                    if state[i] <= 1 {
                        false
                    } else {
                        let max_delta = u32::from(state[i] - 1).min(2 * root).max(1) as u16;
                        let delta = rng.range_u16(1, max_delta);
                        if let Some(next) = state[j].checked_add(delta) {
                            state[i] -= delta;
                            state[j] = next;
                            true
                        } else {
                            false
                        }
                    }
                } else if move_kind == 8 && state.len() < r_max {
                    let i = rng.range_usize(0, state.len());
                    if state[i] <= 1 {
                        false
                    } else {
                        let a = rng.range_u16(1, state[i] - 1);
                        let b = state[i] - a;
                        state[i] = a;
                        state.push(b);
                        true
                    }
                } else if state.len() > 2 {
                    let i = rng.range_usize(0, state.len());
                    let mut j = rng.range_usize(0, state.len() - 1);
                    if j >= i {
                        j += 1;
                    }
                    let (hi, lo) = if i > j { (i, j) } else { (j, i) };
                    let merged = state[lo].saturating_add(state[hi]);
                    state[lo] = merged;
                    state.swap_remove(hi);
                    true
                } else {
                    false
                };
                if !mutated || state.iter().any(|&q| q == 0) {
                    state = old_state;
                    continue;
                }
                let new_score = score_parts(&state, d);
                let delta = i64::from(new_score) - i64::from(old_score);
                let cooling = 3_u64 + 29_u64 * u64::from(step) / u64::from(cfg.anneal_steps.max(1));
                let accept = delta >= 0 || {
                    let penalty = (-delta).min(8) as u32;
                    let denom = cooling.saturating_pow(penalty).max(2);
                    rng.next_u64() % denom == 0
                };
                if accept {
                    anneal_accepts += 1;
                    score = new_score;
                    let mut canonical = state.clone();
                    canonical.sort_unstable_by(|a, b| b.cmp(a));
                    update_best(&mut by_l, l as u32, score, canonical, "anneal");
                } else {
                    state = old_state;
                    score = old_score;
                }
            }
        }
    }

    DenResult {
        d,
        by_l,
        structured_states,
        exact_small_states,
        random_states,
        anneal_moves,
        anneal_accepts,
    }
}

fn candidate_cost_cmp(a: &Candidate, b: &Candidate) -> Ordering {
    let left = u128::from(a.l) * u128::from(a.l) * u128::from(b.d);
    let right = u128::from(b.l) * u128::from(b.l) * u128::from(a.d);
    left.cmp(&right)
        .then_with(|| b.witness.score.cmp(&a.witness.score))
        .then_with(|| a.d.cmp(&b.d))
        .then_with(|| a.l.cmp(&b.l))
}

#[inline]
fn same_cost(a: &Candidate, b: &Candidate) -> bool {
    u128::from(a.l) * u128::from(a.l) * u128::from(b.d)
        == u128::from(b.l) * u128::from(b.l) * u128::from(a.d)
}

fn json_array_u16(values: &[u16]) -> String {
    let body = values
        .iter()
        .map(u16::to_string)
        .collect::<Vec<_>>()
        .join(",");
    format!("[{body}]")
}

fn floor_edges(parts: &[u16], d: u32) -> String {
    let mut out = String::from("[");
    let mut first = true;
    for i in 0..parts.len() {
        for j in (i + 1)..parts.len() {
            let w = u32::from(parts[i]) * u32::from(parts[j]) / d;
            if w == 0 {
                continue;
            }
            if !first {
                out.push(',');
            }
            first = false;
            out.push_str(&format!("[{i},{j},{w}]"));
        }
    }
    out.push(']');
    out
}

fn write_outputs(
    cfg: &Config,
    t_max: u32,
    elapsed: f64,
    mut results: Vec<DenResult>,
) -> std::io::Result<()> {
    fs::create_dir_all(&cfg.out_dir)?;
    results.sort_by_key(|r| r.d);
    let structured_states: u64 = results.iter().map(|r| r.structured_states).sum();
    let exact_small_states: u64 = results.iter().map(|r| r.exact_small_states).sum();
    let random_states: u64 = results.iter().map(|r| r.random_states).sum();
    let anneal_moves: u64 = results.iter().map(|r| r.anneal_moves).sum();
    let anneal_accepts: u64 = results.iter().map(|r| r.anneal_accepts).sum();

    // For each exact reached score retain only its cheapest candidate.  A
    // descending suffix minimum then gives the cheapest candidate reaching
    // every threshold M.  This is O(number_of_states + M), unlike the old
    // cost-sort plus repeated prefix filling, which became quadratic at M=1e5.
    let mut best_reach: Vec<Option<Candidate>> = (0..=cfg.m_max).map(|_| None).collect();
    let mut candidate_states_seen = 0_usize;
    for result in results {
        for (l, witness) in result.by_l.into_iter().enumerate() {
            if let Some(witness) = witness {
                if witness.score > 0 {
                    candidate_states_seen += 1;
                    let cap = witness.score.min(cfg.m_max) as usize;
                    let candidate = Candidate {
                        d: result.d,
                        l: l as u32,
                        witness,
                    };
                    let replace = best_reach[cap]
                        .as_ref()
                        .is_none_or(|old| candidate_cost_cmp(&candidate, old) == Ordering::Less);
                    if replace {
                        best_reach[cap] = Some(candidate);
                    }
                }
            }
        }
    }
    let mut by_m: Vec<Option<usize>> = vec![None; cfg.m_max as usize + 1];
    let mut current: Option<usize> = None;
    for m in (1..=cfg.m_max as usize).rev() {
        if let Some(candidate) = best_reach[m].as_ref() {
            let improve = current.is_none_or(|idx| {
                candidate_cost_cmp(candidate, best_reach[idx].as_ref().unwrap()) == Ordering::Less
            });
            if improve {
                current = Some(m);
            }
        }
        by_m[m] = current;
    }
    let unresolved = by_m.iter().skip(1).filter(|entry| entry.is_none()).count();
    if unresolved != 0 {
        eprintln!("warning: {unresolved} target scores were not reached");
    }

    let mut csv = BufWriter::new(File::create(cfg.out_dir.join("candidates_by_m.csv"))?);
    writeln!(csv, "m,cost,d,l,score,parts,method")?;
    let mut jsonl = BufWriter::new(File::create(cfg.out_dir.join("candidates_by_m.jsonl"))?);
    writeln!(csv, "0,0,1,0,0,,zero")?;
    writeln!(
        jsonl,
        "{{\"m\":0,\"score\":0,\"cost\":0.0,\"cost_squared\":\"0\",\"construction\":{{\"denominator\":1,\"parts\":[]}},\"method\":\"zero\",\"search_scope\":\"finite common-denominator grids\"}}"
    )?;
    for m in 1..=cfg.m_max as usize {
        let Some(idx) = by_m[m] else { continue };
        let c = best_reach[idx].as_ref().unwrap();
        let cost = c.l as f64 / (c.d as f64).sqrt();
        let parts_text = c
            .witness
            .parts
            .iter()
            .map(u16::to_string)
            .collect::<Vec<_>>()
            .join(" ");
        writeln!(
            csv,
            "{m},{cost:.15},{},{},{},\"{}\",{}",
            c.d, c.l, c.witness.score, parts_text, c.witness.method
        )?;
        writeln!(
            jsonl,
            "{{\"m\":{m},\"score\":{},\"cost\":{cost:.15},\"cost_squared\":\"{}/{}\",\"construction\":{{\"denominator\":{},\"parts\":{}}},\"method\":\"{}\",\"search_scope\":\"d=1..{}, cost={}..{}, complete-core two-level under q<=factor*sqrt(d); selected exact alphabets; random motifs and annealing heuristic\"}}",
            c.witness.score,
            u64::from(c.l) * u64::from(c.l),
            c.d,
            c.d,
            json_array_u16(&c.witness.parts),
            c.witness.method,
            cfg.d_max,
            cfg.cost_min,
            t_max
        )?;
    }

    // Unique threshold states (candidate actual steps in this search).
    let mut frontier = BufWriter::new(File::create(cfg.out_dir.join("frontier_states.jsonl"))?);
    let mut step_csv = BufWriter::new(File::create(cfg.out_dir.join("frontier_steps.csv"))?);
    writeln!(step_csv, "range_start,step_m,cost,d,l,score,parts,method")?;
    let mut step_count = 0_u32;
    let mut m = 1_usize;
    while m <= cfg.m_max as usize {
        let Some(idx) = by_m[m] else {
            m += 1;
            continue;
        };
        let c = best_reach[idx].as_ref().unwrap();
        let range_start = m;
        let mut range_end = m;
        while range_end < cfg.m_max as usize {
            let Some(next_idx) = by_m[range_end + 1] else {
                break;
            };
            if !same_cost(c, best_reach[next_idx].as_ref().unwrap()) {
                break;
            }
            range_end += 1;
        }
        step_count += 1;
        let cost = c.l as f64 / (c.d as f64).sqrt();
        let parts_text = c
            .witness
            .parts
            .iter()
            .map(u16::to_string)
            .collect::<Vec<_>>()
            .join(" ");
        writeln!(
            step_csv,
            "{range_start},{range_end},{cost:.15},{},{},{},\"{}\",{}",
            c.d, c.l, c.witness.score, parts_text, c.witness.method
        )?;
        writeln!(
            frontier,
            "{{\"range_start\":{range_start},\"step_m\":{range_end},\"score\":{},\"cost\":{cost:.15},\"cost_squared\":\"{}/{}\",\"construction\":{{\"denominator\":{},\"parts\":{},\"floor_edges\":{}}},\"method\":\"{}\",\"search_scope\":{{\"d_min\":1,\"d_max\":{},\"cost_min\":{},\"cost_max\":{},\"structured_q_factor\":{},\"heuristic\":true}}}}",
            c.witness.score,
            u64::from(c.l) * u64::from(c.l),
            c.d,
            c.d,
            json_array_u16(&c.witness.parts),
            floor_edges(&c.witness.parts, c.d),
            c.witness.method,
            cfg.d_max,
            cfg.cost_min,
            t_max,
            cfg.structured_q_factor
        )?;
        m = range_end + 1;
    }

    let summary = format!(
        "{{\n  \"version\": \"0.4.0\",\n  \"m_max\": {},\n  \"d_max\": {},\n  \"cost_max\": {},\n  \"cost_min\": {},\n  \"threads\": {},\n  \"seed\": {},\n  \"structured_enabled\": {},\n  \"structured_q_factor\": {},\n  \"exact_alphabets_enabled\": {},\n  \"random_motifs_per_d\": {},\n  \"anneal_chains_per_d\": {},\n  \"anneal_steps_per_chain\": {},\n  \"elapsed_seconds\": {:.6},\n  \"structured_states\": {},\n  \"exact_alphabet_states\": {},\n  \"random_states_scored\": {},\n  \"anneal_moves\": {},\n  \"anneal_accepts\": {},\n  \"candidate_states_retained\": {},\n  \"frontier_step_count\": {},\n  \"unresolved_targets\": {},\n  \"coverage\": \"Optional complete-core homogeneous/two-level slice under configurable q<=factor*sqrt(d) and cost>=cost_min; optional exact complete-core count-vector slices for selected d=5,6,12,16,20,36,45,80 (including part 10),147,180,272,288,379 alphabets; random 3/4-level motifs and fixed-cost annealing elsewhere.\",\n  \"bias_warning\": \"This is a conjecture generator. It does not exhaust arbitrary partitions, denominators above d_max, irrational multi-radical constructions, or all local maxima.\"\n}}\n",
        cfg.m_max,
        cfg.d_max,
        t_max,
        cfg.cost_min,
        cfg.threads,
        cfg.seed,
        cfg.structured,
        cfg.structured_q_factor,
        cfg.exact_alphabets,
        cfg.random_motifs,
        cfg.anneal_chains,
        cfg.anneal_steps,
        elapsed,
        structured_states,
        exact_small_states,
        random_states,
        anneal_moves,
        anneal_accepts,
        candidate_states_seen,
        step_count,
        unresolved
    );
    fs::write(cfg.out_dir.join("search_summary.json"), summary)?;
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let cfg = parse_config();
    let t_max = triangular_budget(cfg.m_max);
    fs::create_dir_all(&cfg.out_dir)?;
    eprintln!(
        "search start: M<= {}, d<= {}, cost<= {}, threads={}, seed={}",
        cfg.m_max, cfg.d_max, t_max, cfg.threads, cfg.seed
    );
    let start = Instant::now();
    let next_d = Arc::new(AtomicUsize::new(1));
    let cfg_arc = Arc::new(cfg.clone());
    let (tx, rx) = mpsc::channel();
    let worker_count = cfg.threads.min(cfg.d_max as usize);
    let mut handles = Vec::new();
    for _ in 0..worker_count {
        let next_d = Arc::clone(&next_d);
        let cfg = Arc::clone(&cfg_arc);
        let tx = tx.clone();
        handles.push(thread::spawn(move || {
            loop {
                let d = next_d.fetch_add(1, AtomicOrdering::Relaxed) as u32;
                if d > cfg.d_max {
                    break;
                }
                let result = search_denominator(&cfg, d, t_max);
                if tx.send(result).is_err() {
                    break;
                }
            }
        }));
    }
    drop(tx);
    let mut results = Vec::with_capacity(cfg.d_max as usize);
    for result in rx {
        results.push(result);
        if results.len() % 16 == 0 || results.len() == cfg.d_max as usize {
            eprintln!("completed denominators: {}/{}", results.len(), cfg.d_max);
        }
    }
    for handle in handles {
        handle.join().map_err(|_| "worker thread panicked")?;
    }
    let elapsed = start.elapsed().as_secs_f64();
    write_outputs(&cfg, t_max, elapsed, results)?;
    eprintln!("done in {elapsed:.3}s; outputs: {}", cfg.out_dir.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_scores_for_regression_anomalies() {
        assert_eq!(score_parts(&[4, 3, 3, 2], 6), 8);
        assert_eq!(score_parts(&[5, 5, 5, 3, 2], 5), 31);
        assert_eq!(score_parts(&[6, 6, 4, 3, 3, 2], 6), 38);
        assert_eq!(score_parts(&[6, 6, 6, 6, 6, 4, 4, 3], 12), 58);
    }

    #[test]
    fn rational_cost_order_uses_no_float() {
        let make = |d, l| Candidate {
            d,
            l,
            witness: Witness {
                score: 1,
                parts: vec![1, 1],
                method: "test",
            },
        };
        assert_eq!(
            candidate_cost_cmp(&make(6, 12), &make(15, 19)),
            Ordering::Less
        );
        assert!(same_cost(&make(5, 20), &make(20, 40)));
    }

    #[test]
    fn triangular_budget_is_first_covering_integer() {
        assert_eq!(triangular_budget(100), 15);
        assert_eq!(triangular_budget(500), 33);
        assert_eq!(triangular_budget(2_000), 64);
        assert_eq!(triangular_budget(u32::MAX), 92_683);
    }

    #[test]
    fn two_level_bounds_clamp_before_u16_conversion() {
        // 6_553_601 is 100 * 65_536 + 1. Narrowing the L-derived bound first
        // used to turn it into 1 even though 360 support slots remain.
        assert_eq!(
            two_level_count_bounds(361, 1, 1, 1, 0, 6_553_602, 1),
            Some((1, 360))
        );

        // The old lower-bound cast wrapped 65_537 to 1 and admitted an
        // impossible count despite the support limit of 360.
        assert_eq!(
            two_level_count_bounds(361, 1, 1, 1, 65_538, 6_553_602, 1),
            None
        );
    }

    #[test]
    fn balanced_parts_reject_values_that_do_not_fit_u16() {
        assert_eq!(balanced_parts(131_070, 2), Some(vec![u16::MAX; 2]));
        assert_eq!(balanced_parts(131_071, 2), None);
    }

    #[test]
    fn d80_exact_slice_finds_part_ten_constructions() {
        let alphabet = exact_alphabet_values(80).unwrap();
        assert!(alphabet.contains(&10));

        let mut with_part_ten = vec![None; 101];
        exact_alphabet(80, alphabet, 100, 20, &mut with_part_ten);
        let mut without_part_ten = vec![None; 101];
        exact_alphabet(80, &[5, 16, 20], 100, 20, &mut without_part_ten);
        let found = with_part_ten[40].as_ref().unwrap();
        assert_eq!(found.score, 6);
        assert_eq!(found.parts, vec![10, 10, 10, 10]);
        assert!(without_part_ten[40].as_ref().unwrap().score < found.score);

        let known_b4 = [(20, 18_947), (16, 5), (10, 1)];
        assert_eq!(score_levels(&known_b4, 80), 897_841_529);
    }
}
