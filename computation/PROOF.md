# Minimum maximal no-three-in-line sets on the 14 × 14 grid

**The minimum cardinality is 12.** These notes justify the two search programs and the finite computation needed for the lower bound. See [README.md](README.md) for commands and attribution.

## Definition and upper bound

Label the integer points of [0,13]² by x + 14y, with y increasing downward. A set S is legal if it has no collinear triple. Its covered set comprises S and all grid points on every line through a pair of S. A vacant point can be added legally exactly when it is uncovered. Thus maximality of a legal set means full coverage.

Ed Pegg Jr's example can be given by the following rows. All other rows are empty.

| y | x coordinates |
|---|---|
| 0, 13 | 0, 13 |
| 3, 10 | 6, 7 |
| 6, 7 | 3, 10 |

For points p, q, r test whether (qₓ − pₓ)(rᵧ − pᵧ) = (qᵧ − pᵧ)(rₓ − pₓ). None of the 220 triples passes. Among the 184 vacant sites, exactly 100, 60 and 24 are on one, two and three secants respectively. The verifier recomputes [pegg.csv](pegg.csv) by this test. Using just segments would miss 64 sites. For example, (3,1) lies only on the extension through (3,6) and (3,7).

## The shortest required secant

Write L for the number of grid sites on a line. Counting the endpoints separately leaves at most L − 2 additional sites per pair. At most six counters cover at most 6 + 15 × 12 = 186 sites. At seven counters, allow five extra sites for each pair. Only the two axial and two unit diagonal directions can require more, since all other primitive steps change a coordinate by at least two. Pairs of one direction have disjoint endpoints by legality. Each axial direction therefore contributes excess at most 3 × 7. In either unit diagonal direction only one line has length 14, so the excess is at most 7 + 6 + 6. This gives at most 7 + 21 × 5 + 2 × 21 + 2 × 19 = 192 sites.

For m counters with all secants of length at most D, form a budget for each site. Take the largest m − 1 values of L − 2 on distinct lines of lengths 2 through D through this site, padding with zeros, and sum them. An occupied site has m − 1 distinct incident secants. Summing the largest m budgets bounds twice the total potential gain from all pairs. Hence coverage is at most m plus half this sum, rounded down. The resulting bound increases weakly with D. The verifier computes the budgets by grouping pairs by normalized affine line equation and checking incidence by substitution.

| m | D | bound at D | bound at D+1 | required maximum length at least | eligible seeds |
|---:|---:|---:|---:|---:|---:|
| 8 | 13 | 184 | 252 | 14 | 392 |
| 9 | 10 | 183 | 200 | 11 | 500 |
| 10 | 8 | 189 | 199 | 9 | 545 |
| 11 | 6 | 174 | 220 | 7 | 741 |

## Pair orbits

The eight symmetries of the square act on the 19,110 unordered pairs. Represent each orbit by its lexicographically least sorted pair (a,b). For lengths 7 through 14 the orbit counts are 180, 16, 20, 25, 30, 36, 42 and 392. Both programs number all orbits starting at zero by increasing (−L,a,b). The first 741 constitute [roots.csv](roots.csv).

Order orbits with longer lines first. In any hypothetical solution take a pair from its earliest orbit. A symmetry taking that pair to the orbit representative moves the entire solution with it. All pair orbits are unchanged. Consequently it suffices to search from each representative while prohibiting pairs in strictly earlier orbits. Equal orbits remain allowed. This covers arbitrary asymmetric sets and may represent a solution several times.

* A uses the numbering order. It computes the least pair image by rotations and reflection.
* B marks all images of each new pair by coordinate reversals and transposition. For pruning it orders representatives by (−L,−d,−b,−a), where d is the distance of a row or column from its nearest parallel edge and −1 otherwise. It deletes all images of strictly earlier pairs.

For Pegg's example, A selects seed 12, the pair (0,13), with four tied pairs. B selects seed 355, the pair (48,146). Numbers here denote point IDs. Equal seed IDs across the two searches need not have the same eligible completions.

## The shared coverage test

At a node keep a legal set S, the uncovered sites U and the eligible additions E within U. Each p in E has a gain set consisting of p and all sites of U on its lines with old counters. Write g(p) for its size. When adding p, remove its gain set from U. Intersect the remaining options with the new U and the allowed partners of p. This excludes exactly the new collinearities and prohibited pairs among those options. Test for empty U before checking the depth cap.

Let a legal completion add a subset F of E of size f ≤ r. A takes r to be the minimum of the slots remaining and the number of eligible additions. B uses the slots remaining. Single additions cover at most the sum of g(p) over F. Each pair of F can contribute at most |ℓ ∩ U| − 2 more sites on its line ℓ since the endpoints are counted already.

Allow three sites per future pair and define e(ℓ) = max(0, |ℓ ∩ U| − 5). Future pairs have distinct lines by legality. None of those lines contains an old point. Both endpoints must be eligible and have an allowed partner on the line. The searches can ignore a line failing these conditions or a point incidence lacking an allowed partner. Keeping extra lines can only weaken an upper bound.

At each p, let T(p) bound the sum of the excesses of any at most r − 1 usable lines through p. Counting every excess at both ends and replacing f(f − 1) by r(r − 1) gives the necessary condition

    2|U| ≤ 3r(r − 1) + Σ over p in F of [2g(p) + T(p)].

All scores in brackets are nonnegative. This includes completions using fewer than the available slots.

### Implementation of the excess bound

Positive excess requires at least six sites. Hence a primitive step has maximum absolute coordinate at most two. At a site there are at most four principal directions and four others of slopes ±2 or ±1/2. The latter give at most seven sites each.

A forms line masks by determinants. For each z in {0,1,2,4} it uses the following upper bound for T(p), summing over retained lines through p.

    (r − 1)z + Σ max(0, e(ℓ) − z)

Paying up to z per used line and counting the remainder even for unused lines proves this bound. Another bound is (r − 1) max(0,L − 5) for seed length L. A takes the minimum of these five upper bounds. Its four packed byte sums cannot carry, since each is at most 8 × 9 = 72. The optional scalar path computes the same fields by direct intersections.

B constructs lines by primitive stepping and sums the largest r − 1 retained excesses, padding with zeros. A lookup table indexes multisets of four principal entries in 0 through 9 and four other entries in 0 through 2. There are 715 and 15 multisets respectively. With at most two slots left B simply enumerates the remaining branches. Both programs have score buckets of size 512, sufficient since a score is at most 2 × 196 + 72.

### Exhaustive branching

Sort eligible sites by decreasing score. Any completion has a first member in this order. Branching on that member leaves its later members available unless a proved exclusion applies. At each suffix the largest r scores, padded with zeros, bound the score sum of any possible completion there. If their sum falls strictly below 2|U| − 3r(r − 1), discard the entire suffix. A preliminary test using r times the maximum score is also safe.

A maintains the sum incrementally and may remove a last site when its score plus the best r − 1 others falls strictly below the threshold. That excludes every remaining completion using that site. Old scores still overestimate what is possible after shrinking the suffix. B recomputes the sum and retains low-scoring sites for child branches. Both preserve equality.

By induction on the remaining slots, a negative traversal excludes every eligible completion of its seed. All 741 rows of each cap-11 traversal have zero successes at every tested size. Together with the length argument this excludes every size through 11, giving the claimed minimum with Pegg's construction. This is a computer-assisted proof. The substantive check is to replay a complete cap-11 traversal from source.
