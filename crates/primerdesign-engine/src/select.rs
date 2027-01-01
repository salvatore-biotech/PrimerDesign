//! Exact selection of compatible pairs: a maximum independent set with the
//! fewest penalty, found by branch and bound.

/// Where the 3' ends of a pair lie on the template.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Conflict {
    /// 3' position of the left primer.
    pub left: usize,
    /// 3' position of the right primer.
    pub right: usize,
    /// Penalty of the pair, not negative.
    pub penalty: f64,
}

/// The chosen pairs.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Selection {
    /// Indices into the input, by increasing penalty.
    pub chosen: Vec<usize>,
    /// `false` if the search budget ran out: the set is compatible but a
    /// larger or cheaper one may exist.
    pub optimal: bool,
}

/// Elementary operations spent before giving up on proving optimality: a few
/// hundredths of a second.
const WORK_BUDGET: u64 = 10_000_000;

/// Sets of pairs as bit masks. Bit `i` is the `i`-th cheapest pair.
struct Search<'a> {
    sorted: &'a [Conflict],
    /// For every pair, the pairs it excludes (itself included).
    excludes: Vec<Vec<u64>>,
    distance: usize,
    work: u64,
    budget: u64,
    best: Option<(f64, Vec<usize>)>,
    current: Vec<usize>,
    /// The left and right stretch of every pair.
    buckets: Vec<(usize, usize)>,
    /// For every stretch, the last count that saw it on the left and right.
    seen: Vec<(u64, u64)>,
    stamp: u64,
}

fn members(set: &[u64]) -> impl Iterator<Item = usize> + '_ {
    set.iter().enumerate().flat_map(|(word, &bits)| {
        std::iter::successors((bits != 0).then_some(bits), |b| {
            let rest = b & (b - 1);
            (rest != 0).then_some(rest)
        })
        .map(move |b| word * 64 + b.trailing_zeros() as usize)
    })
}

impl Search<'_> {
    fn compatible(&self, a: usize, b: usize) -> bool {
        (self.excludes[a][b / 64] >> (b % 64)) & 1 == 0
    }

    /// Extends `current` to `size` pairs taken from `open`, cheapest first.
    fn extend(&mut self, size: usize, sum: f64, open: &mut [u64]) {
        if self.current.len() == size {
            if self.best.as_ref().is_none_or(|(b, _)| sum < *b) {
                self.best = Some((sum, self.current.clone()));
            }
            return;
        }
        let need = size - self.current.len();
        let candidates: Vec<usize> = members(open).collect();
        self.work += (open.len() + candidates.len()) as u64;
        for position in 0..candidates.len() {
            if candidates.len() - position < need || self.work >= self.budget {
                return;
            }
            // Penalties only grow along the list: bound, and stop the scan.
            let Some(floor) = self.floor(&candidates[position..], need) else {
                return;
            };
            if self.best.as_ref().is_some_and(|(b, _)| sum + floor >= *b) {
                return;
            }
            let index = candidates[position];
            // Later branches must not take this pair again.
            open[index / 64] &= !(1 << (index % 64));
            let mut rest: Vec<u64> = open
                .iter()
                .zip(&self.excludes[index])
                .map(|(&o, &x)| o & !x)
                .collect();
            self.work += open.len() as u64;
            if need > 1 && self.bucket_bound(&rest) < need - 1 {
                continue;
            }
            self.current.push(index);
            self.extend(size, sum + self.sorted[index].penalty, &mut rest);
            self.current.pop();
        }
    }

    /// Lower bound on the penalty of `need` compatible pairs out of
    /// `candidates` (cheapest first), or `None` if there cannot be that many.
    /// They use `need` different stretches on each side, so they cost at least
    /// the cheapest pair of each of the `need` cheapest stretches.
    fn floor(&mut self, candidates: &[usize], need: usize) -> Option<f64> {
        self.stamp += 1;
        let stamp = self.stamp;
        let (mut left, mut right) = ((0, 0.0), (0, 0.0));
        for &index in candidates {
            self.work += 1;
            let penalty = self.sorted[index].penalty;
            let (l, r) = self.buckets[index];
            let new_left = std::mem::replace(&mut self.seen[l].0, stamp) != stamp;
            let new_right = std::mem::replace(&mut self.seen[r].1, stamp) != stamp;
            for ((found, sum), new) in [(&mut left, new_left), (&mut right, new_right)] {
                if *found < need && (new || self.distance == 0) {
                    *found += 1;
                    *sum += penalty;
                }
            }
            if left.0 == need && right.0 == need {
                return Some(left.1.max(right.1));
            }
        }
        None
    }

    /// Upper bound on the independent set within `set`: pairs whose 3' end
    /// falls in the same stretch of `distance` positions exclude each other.
    fn bucket_bound(&mut self, set: &[u64]) -> usize {
        self.stamp += 1;
        let stamp = self.stamp;
        let (mut indices, mut left, mut right) = (0, 0, 0);
        for index in members(set) {
            indices += 1;
            if self.distance > 0 {
                let (l, r) = self.buckets[index];
                left += usize::from(std::mem::replace(&mut self.seen[l].0, stamp) != stamp);
                right += usize::from(std::mem::replace(&mut self.seen[r].1, stamp) != stamp);
            }
        }
        self.work += (set.len() + 4 * indices) as u64;
        if self.distance == 0 {
            indices
        } else {
            left.min(right)
        }
    }
}

/// Numbers the stretches of `width` positions that the 3' ends fall in, so that
/// both sides of every pair index one short table.
fn buckets(sorted: &[Conflict], width: usize) -> (Vec<(usize, usize)>, usize) {
    let width = width.max(1);
    let mut used: Vec<usize> = sorted
        .iter()
        .flat_map(|c| [c.left / width, c.right / width])
        .collect();
    used.sort_unstable();
    used.dedup();
    let number = |position: usize| used.partition_point(|&u| u < position / width);
    let numbered = sorted
        .iter()
        .map(|c| (number(c.left), number(c.right)))
        .collect();
    (numbered, used.len())
}

/// The largest set of at most `count` pairs whose 3' ends differ by at least
/// `distance` on both strands; among those of that size, the one with the
/// smallest total penalty.
#[must_use]
pub fn select_pairs(items: &[Conflict], count: usize, distance: usize) -> Selection {
    select_within(items, count, distance, WORK_BUDGET)
}

/// [`select_pairs`] with its own work budget.
pub(crate) fn select_within(
    items: &[Conflict],
    count: usize,
    distance: usize,
    budget: u64,
) -> Selection {
    let mut order: Vec<usize> = (0..items.len()).collect();
    order.sort_by(|&a, &b| {
        items[a]
            .penalty
            .total_cmp(&items[b].penalty)
            .then(a.cmp(&b))
    });
    let sorted: Vec<Conflict> = order.iter().map(|&i| items[i]).collect();
    let words = sorted.len().div_ceil(64);
    let excludes = sorted
        .iter()
        .enumerate()
        .map(|(i, a)| {
            let mut mask = vec![0u64; words];
            for (j, b) in sorted.iter().enumerate() {
                if i == j
                    || a.left.abs_diff(b.left) < distance
                    || a.right.abs_diff(b.right) < distance
                {
                    mask[j / 64] |= 1 << (j % 64);
                }
            }
            mask
        })
        .collect();
    let (buckets, stretches) = buckets(&sorted, distance);
    let mut search = Search {
        buckets,
        seen: vec![(0, 0); stretches],
        stamp: 0,
        sorted: &sorted,
        excludes,
        distance,
        work: 0,
        budget,
        best: None,
        current: Vec::new(),
    };
    // A greedy set is the fallback if the budget runs out.
    let mut greedy: Vec<usize> = Vec::new();
    for i in 0..sorted.len() {
        if greedy.len() < count && greedy.iter().all(|&g| search.compatible(g, i)) {
            greedy.push(i);
        }
    }
    let mut all = vec![0u64; words];
    for i in 0..sorted.len() {
        all[i / 64] |= 1 << (i % 64);
    }
    let largest = count.min(search.bucket_bound(&all).max(greedy.len()));
    for size in (greedy.len().max(1)..=largest).rev() {
        search.extend(size, 0.0, &mut all.clone());
        if search.best.is_some() || search.work >= budget {
            break;
        }
    }
    let optimal = search.work < budget;
    let set = match search.best {
        Some((_, set)) if set.len() >= greedy.len() => set,
        _ => greedy,
    };
    Selection {
        chosen: set.iter().map(|&i| order[i]).collect(),
        optimal,
    }
}
