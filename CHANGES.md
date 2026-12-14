# Changes

## Version 1.1, 14 December 2026

- Reference [8] now cites the companion paper by its Zenodo DOI, 10.5281/zenodo.25202426. The page header reads v1.1.
- README gains a Cite section with both DOIs, and CITATION.cff is added.

## Revision of 14 December 2026

The mathematics is unchanged. A full check of every theorem and number found no errors.

- Theorem 1 now says the two deterministic bounds are constructed deterministically, and that the
  70.225% bound comes from a randomized construction that runs in expected polynomial time and
  holds for n ≥ 3.73 × 10¹⁵ (natural logarithm in w). The proof on page 5 states the threshold and
  why a failed draw can be detected and repeated.
- Page 4 names the relay split of Bentert, Avin and Schmid [1, §3.1] by what it does, since that
  paper gives it no name.
- Reference [7] now cites the GÉANT data paper (Uhlig, Quoitin, Lepropre and Balon, ACM SIGCOMM CCR
  36(1), 2006, 83–86) as well as the mirror revision.
- README: the 70.225% bound is labeled randomized with its range, and the balanced-traffic table
  notes that the paper's third column is a different measure.
- `independent/` adds checks written separately from the planner: exact bounds, the 64-node
  certificate with a separate ceiling solver, and MILP comparisons on small networks.
