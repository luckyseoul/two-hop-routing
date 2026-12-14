# Two-hop routing validation

This package tests [the released planner and seven-page draft at 60860d1](https://github.com/luckyseoul/two-hop-routing/tree/60860d1facea7ce920e8c130c09dacb3a14928b3). All experiments use divisible demand, a known static matrix, one transmission and reception per port per slot, and exactly 2n−1 equal slots. Each served request takes one or two hops. Self-demands consume switch capacity unless explicitly excluded.

**Verdict.** The proof audit found no mathematical error. A fixed topology with optimized routes matched full throughput on every historical trace. The clearest gain in these traces was a reduction in how much traffic needed a second hop. On dense synthetic inputs, a different demand-aware design achieved consistently higher throughput.

## Integrated planner

The optional `--optimize` mode checks the rounded candidate against the default plan. It improved 82 of 141 cases and retained the other 59, including all 48 already at full service. No rate decreased. The [integrated run](results/hybrid.csv) uses only input size and line sums to choose a solver path. The comparison scripts separately reproduce the historical baselines. The hybrid was designed after examining these data, so these figures are regression results, not a blind evaluation.

## 1. Historical traffic

The comparison holds the normalized requests, degree, service rate and hop limit fixed. Every schedule below delivered 100% of the requests. Entries give the mean fraction of traffic using a relay, with each snapshot weighted equally.

| Workload | Snapshots | Fixed topology, minimum | Released planner | Reduction in mean relay share |
|---|---:|---:|---:|---:|
| Abilene | 36 | 12.91% | 1.92% | 85.14% |
| GÉANT | 12 | 30.20% | 2.04% | 93.26% |
| Abilene, remote only | 36 | 12.47% | 1.51% | 87.88% |
| GÉANT, remote only | 12 | 31.97% | 1.75% | 94.54% |

The original fixed topology is the biased mesh with two arcs to each other node and one loop. For the remote-only sensitivity check, remove self-traffic before normalization and give each fixed input's loop slot to its cyclic successor. The latter is a separate fixed comparator that spends all its slots on cross traffic. Both allow traffic-specific routes. The planner can also change the topology per snapshot.

For the original inputs, the fixed mesh attained the exact minimum relay volume forced by direct capacities on every snapshot. With T the busiest line, W the traffic and G the arc counts, each pair must relay at least max(0, dWᵢⱼ − TGᵢⱼ) in units of 1/T slots. A feasible plan attaining their sum proves optimality on that mesh. For remote-only cases where this bound falls short, the verifier checks a matching lower bound from nonnegative arc prices. It charges each required unit the cheapest path price plus a unit surcharge for a two-hop path, then subtracts the priced arc capacities.

This supports an advantage over these specific fixed topologies. The comparison does not determine the best fixed topology across all snapshots. A 93.26% reduction in the mean relay share on GÉANT corresponds to about 21.63% fewer total hop transmissions per delivered unit when averaging the normalized shares. Neither number measures hardware energy, latency, or additional throughput. The original planner was tuned on Abilene. The remote-only runs reuse the same snapshots.

## 2. Synthetic traffic

Median percentage of requests served in 10 balanced matrices per size.

| Nodes | Direct optimum | Overlap adaptation | Fixed mesh | Released planner | Rounded topology and optimized routing |
|---:|---:|---:|---:|---:|---:|
| 16 | 66.56 | 66.43 | 84.11 | 90.50 | 95.15 |
| 32 | 67.67 | 67.06 | 83.97 | 91.50 | 95.58 |
| 64 | 68.72 | 67.38 | 84.02 | 91.50 | 95.71 |

The original 64-node sample 8 produced 68.00% direct, 83.96% on the fixed mesh, 92% with the planner, and 95.74% with the rounded topology. On each of the ten original balanced 64-node matrices, the last method came within 0.19 percentage points of the repository's topology-independent upper bound from unavoidable spill. That bound relaxes row and column constraints separately.

We also generated 15 new dense matrices with zero diagonals, and 15 with 80% of each line assigned to a single derangement. Each size contributes five of each kind. The new dense matrices start with one unit per off-diagonal pair and add 3n weighted random derangements. The heavy cases add weight equal to four times the existing line total in one additional derangement.

| New workload | Nodes | Fixed mesh | Released planner | Rounded topology |
|---|---:|---:|---:|---:|
| Dense, remote only | 16 | 81.46% | 92% | 95.66% |
| Dense, remote only | 32 | 83.53% | 93% | 95.90% |
| Dense, remote only | 64 | 83.51% | 91% | 95.85% |
| Heavy, remote only | 16 | 56.73% | 89% | 0% |
| Heavy, remote only | 32 | 56.09% | 91% | 89.97% |
| Heavy, remote only | 64 | 55.55% | 90% | 89.46% |

The rounded method beat the released planner on all 45 dense balanced cases, including the 15 new ones. The planner beat the rounded method on 10 of 15 heavy inputs. Three of the five 16-node heavy matrices had a positive pair unreachable in two hops on the selected rounded topology. One unreachable pair forces common service to zero. That also happened on all 48 historical inputs for this particular topology selection and padding. No alternative rounding or fallback was substituted.

The suite has 141 inputs in total, comprising the 48 historical cases, 63 existing synthetic cases including uniform and perturbed traffic, and 30 new cases. The released planner beat the fixed mesh on 90 of 93 synthetic inputs and lost on all three uniform matrices. These are controlled examples rather than a representative sample of datacenter workloads. Compute budgets were not equalized. This tests attainable service, without a runtime ranking.

### Comparators

* The overlap implementation adapts [Bentert, Avin and Schmid, §3](https://arxiv.org/pdf/2605.04699) to finite instances. It tries eight seeded, margin-preserving cycle roundings of (n−1)M, adds one arc per cell, caps the spare amount per pair at one for overlap weights, and scales additional service until an arc saturates. Dummy requests are discarded, redundant endpoint loops collapsed and integer allocations checked. The original existence proof leaves the choice of a good rounding unspecified. These measurements belong to this implementation.
* The fixed comparator uses the biased mesh from [Keslassy, Chang, McKeown and Lee, Theorem 9](https://yuba.stanford.edu/~nickm/papers/PID48684.pdf). The topology stays fixed. We optimize its routes for each instance.
* The demand-aware comparator adapts the maximum-cost direct allocation in [Bentert, Avin and Schmid, Proposition 6](https://doi.org/10.1145/3796701.3815941). It pads the matrix to equal margins, floors dM, and assigns the remaining integer slots by a weighted bipartite matching favoring the largest fractional parts. It then optimizes the common service rate on the selected topology, routing only real requests. Ties in the matching and choices of padding can matter. This comparison is an independent hybrid implementation.
* The released planner and direct baseline are unchanged. No benchmark score has been folded into the planner.

For either optimized topology, an LP can maximize the common service fraction over direct and two-hop path variables. At 64 nodes, some runs use iterative proportional fitting of relay allocations or restrict relay columns for speed. Every positive reported lower rate comes from an integer-checked schedule with two batches simulated. For an upper bound assign nonnegative integer arc prices. Divide total priced capacity by the price of routing all demand along the cheapest allowed paths, ignoring competition. This bounds even paths omitted from the optimization. Zero scores require a direct reachability check. CSV decimals display the resulting ratios rounded to floating-point precision.

The largest remaining difference between the feasible and upper rates was below 0.368 percentage points for the fixed mesh and 0.010 points for the rounded comparator. All 45 dense balanced comparisons have gaps below 0.000001 points. The upper bounds apply to the chosen topologies. They do not prove joint optimality. The WAN full-service checks use exact rational schedules in wan.csv, superseding tiny rounding losses in the generic mesh.csv.

## 3. Mathematical review

Separate AI reviews checked the deterministic and probabilistic arguments. A separate C++ verifier imports no planner code. This is internal technical validation. Human peer review and a comprehensive priority search remain outstanding.

* The two-way rounding network preserves line sums. Each fractional interval touches at most two unit intervals per axis. A prefix receives either floor or ceiling of its mass, so the discrepancy is strictly less than one. The square identity, weighted partial sums, Hall matching, exceptional deletion, and relay collision estimates check out. Compressed permutation counts give the polynomial-size representation. The reference program expands explicit slots.
* The C++ run covered 16,541 integer equal-margin matrices with n=3 and margins 1–9 or n=4 and margins 1–4. Across n+1 through 2n+2 slots it checked 95,166 cases, 301,514 roundings and 525,561 deletion sets. It also checked 536,576 two-node cases and 44,870,399 generalized de Bruijn paths. These tests supplement the proof.
* For the 70.225% argument the mean-preserving spread, both orderings of the lower reserve outcomes, endpoint exclusions, simultaneous concentration and local half-capacity bounds hold. The tightest numerical margin is 337/28,090,000,000. For each source and destination the overlap dominates twice both line overflows, so each leg uses at most half the available reserve. Independence is only required within each concentration sum.
* The sufficient inequality in the current draft for exactly 70.225% first holds at 3,729,405,350,503,848 nodes. The smoother finite formula crosses 70% at 57,878,505 nodes. These are thresholds of the estimates. They do not imply physical minimum switch sizes. The experimental planner uses the deterministic candidates and heuristics.
* The revised paper credits Bentert, Avin and Schmid's Proposition 1 for the two-node upper bound at degree three, and Proposition 5 for the direct-throughput predecessor. The endpoint-specific empirical routing gains are separate from the all-input guarantee.

## 4. Exact small optima

The separate solver covers all 231 degree-five three-node capacity matrices, using price bounds to eliminate topologies and exact feasible schedules to certify attainment. Across all 511 nonzero binary matrices and 5,742 additional primitive equal-margin nonbinary integer matrices of margin at most 10, the released planner matched the optimum in 1,458 of 6,253 cases. The mean rates were 87.63% and 92.67%. This enumeration weights each listed matrix equally.

A 20 percentage point gap occurs for rows (7,3,0), (0,4,6), (3,3,4). The released planner returns 70%. The optimum is 90%. The standalone gap.py rechecks the attaining schedule and certifies the upper bound using only 0/1 arc prices over all 252 unordered five-permutation multisets. The guaranteed floor survives this example.

## Reproduction

Run from the current repository root. The released planner in this report refers to the original default mode. The integrated mode is measured separately in [hybrid.csv](results/hybrid.csv). The run used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and a C++17 compiler. Leave Python and C++ assertions enabled. Obtain the pinned traces using the repository's replay script. The original data are not bundled.

~~~sh
python3 -I replay.py cache --download --csv /tmp/replay-validation.csv
python3 -I tests.py
python3 -I benchmarks/checks.py .
python3 -I validation/probability.py
g++ -O2 -std=c++17 validation/finite.cpp -o /tmp/finite-check
/tmp/finite-check
python3 -I validation/gap.py .
python3 -I validation/summarize.py
python3 -I validation/test_hybrid.py
~~~

Recompute the included tables from the checkout root. The two optimization passes can take several minutes. Solver versions may select different tied topologies. Store a fresh run separately before comparing.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p rerun
python3 -I validation/hybrid.py cache > rerun/hybrid.csv
python3 -I validation/planner.py cache > rerun/planner.csv
python3 -I validation/overlap.py cache > rerun/overlap.csv
python3 -I validation/compare.py mesh cache > rerun/mesh.csv
python3 -I validation/compare.py rounded cache > rerun/rounded.csv
python3 -I validation/wan.py cache > rerun/wan.csv
python3 -I validation/remote.py cache > rerun/remote.csv
python3 -I validation/exact_three.py . > rerun/exact_three.csv
~~~

The first three columns identify a workload, size and sample in each multi-size table. Rates are fractions of normalized demand. The lower and upper columns bracket the best common fraction for the specified topology only. The exact three-node file lists each matrix in row-major order.
