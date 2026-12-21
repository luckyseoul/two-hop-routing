# Two-hop routing on reconfigurable switches

[Read the paper](paper/two-hop.pdf) · [Zenodo](https://doi.org/10.5281/zenodo.25202405) · [64-node certificate](#a-certificate-for-the-64-node-example) · [Replay results](replay.csv) · [Test results](test-results.txt)

![A sends 1 unit directly to B and 0.2 through relay R in the next cycle.](figures/relay.png)

For 64 nodes and 127 equal slots, the proposed deterministic guarantee is **65.79%** of every demand. The research draft also gives a separate randomized 70.225% bound, valid from about 3.73 × 10¹⁵ nodes. Independent review is pending.

This is an offline planner for an ideal switch that can change its one-to-one connections every slot. It produces a set of permutations, exact route allocations, and a transmission calendar. The default mode uses standard-library Python 3.10+ and reads only local files unless replay downloads are explicitly requested. It does not log in to a switch or change any live network.

## Try it

From this directory run the following commands.

~~~sh
python3 -I plan.py examples/shift8.json > plan.json
python3 -I check.py examples/shift8.json plan.json
python3 -I dispatch.py examples/shift8.json plan.json calendar.json
python3 -I plan.py examples/shift64.json --summary
python3 -I tests.py
~~~

To change the slot budget, use e.g. `python3 -I plan.py examples/shift64.json --degree 132 > plan64.json`. Check the result with the same input and check.py. A summary omits the allocation details needed by the checker.

An input is a square JSON array of nonnegative integers. Entry i,j is the traffic volume from node i to node j in common units. Use at least two nodes and positive total traffic. Diagonal requests consume switch capacity. Set those entries to zero if local traffic stays local. For n nodes, choose a degree d greater than n. The default is 2n−1 equal-duration slots per cycle. Each endpoint can send on one connection and receive on one connection in a slot.

Let T be the busiest input or output volume. For a rate r, each pair carries r·d·input[i][j]/T slot units per cycle. A rate of one fully serves this normalized matrix. Other ports may be idle. The planner compares an exact direct-only optimum with the constructive two-hop guarantees in the paper, a generalized de Bruijn option, and a greedy attempt to use spare fractions of slots. A direct plan wins ties. The optimizer does not promise the best possible two-hop rate. The asymptotic 70.225% probabilistic argument is a theorem in the draft and is not the finite planner.

## A certificate for the 64-node example

The default planner serves **95.24% of demand** on [shift64.json](examples/shift64.json). Even a network with unlimited hops can serve at most 3968/4027, about 98.53%. The schedule therefore reaches **at least 96.65% of the optimum** on this input.

~~~sh
python3 -I certify64.py
~~~

The script runs the planner, verifies the integer allocation, simulates two batches and checks the bound using exact fractions. No optional solver is needed.

| Measure | Exact value |
| --- | ---: |
| Best direct-only rate | 4160/8001 |
| Two-hop rate | 20/21 |
| Upper bound with any hop count | 3968/4027 |
| Certified fraction of optimum | 20135/20832 |

This synthetic matrix sends 63/64 of each row to its cyclic successor and divides the rest among the 62 other remote nodes. At the upper bound, the best direct allocation uses 124 slots per row for the successor and three for other requests. Counting at least two transmissions for the remainder exhausts all 8,128 available transmissions. The [derivation on page 6](paper/two-hop.pdf#page=6) explains why every larger rate is infeasible.

This is a certificate for one traffic matrix. The [companion calculator](https://github.com/luckyseoul/throughput-complexity) accepts other balanced integer matrices and computes an upper bound without running a planner.

## Optional two-hop optimizer

Use Python 3.12 in a virtual environment for the tested dependency versions.

~~~sh
python3 -m pip install -r requirements-optimize.txt
python3 -I plan.py examples/balanced16.json --optimize > plan.json
python3 -I check.py examples/balanced16.json plan.json
python3 -I dispatch.py examples/balanced16.json plan.json calendar.json
~~~

The API is `solve(w, optimize=True)`. The default schedule stays in place on ties or at full service. Otherwise the optimizer rounds the padded demand matrix by weighted bipartite matching, then routes the real traffic on that topology. It verifies integer loads and simulates delivery before selecting any improvement. The example rises from 90% to 95.01%.

Check the `optimization` field for the solver path, a skipped attempt or a fallback reason. Missing optional libraries, an unreachable request or failed solver checks leave the default result intact. For 48 or more nodes the solver tries proportional fitting on balanced traffic and limits the relay paths on partial traffic. The full path model can use cubic space and take minutes. The returned schedule is feasible, with no claim of global optimality.

[Validation report](validation/README.md) · [Integrated results](validation/results/hybrid.csv) · [Reproduce the comparison](validation/hybrid.py)

## Output

- `slots[t][i]` gives the zero-based destination of input i in slot t. The counts must equal the matrix `capacity`.
- `units` is the exact denominator for one slot of service. `direct[i][j]` and the amounts in `routes` are integers in these subunits. Each route is [source, relay, destination, amount]. Each pair receives `multiplier` times its input volume, in subunits. These are rational weights. A unit need not correspond to a physical packet.
- `rate` is an exact fraction and `best_direct` is the instance-specific optimum using only direct slots. The checker independently proves that optimum with a ceiling test at the stated rate and immediately above it. It also counts both legs of every relay route and checks every capacity. Optional candidate scores are diagnostic.
- In a calendar each transmission is [sender, receiver, phase, original source, final destination, amount]. The phases are direct, stage for current-batch first hops, and forward for the previous batch's second hops. A relay can double-buffer using the sizes in `relay_double_buffer` divided by `units`, in slot volumes. Empty cells can idle. The dispatch simulator verifies two batches through a fill, steady and drain cycle. It detects same-cycle use of unavailable relay traffic.
- For the uniform option, extra fixed reserves are searched on the same topology. For each line and reserve s, the upper rate is the minimum over subsets of positive entries of (ns/2 + sum of capacities minus s per selected entry) divided by total selected normalized demand and d. A minimizing subset can be taken as a prefix sorted by (capacity−s)/demand, since only positive spill terms constrain the bound. Use `--no-polish` to skip that search.

## Balanced traffic

With 64 nodes, the optional optimizer raised median service from **91.50% to 95.71%** on ten dense balanced inputs. These are offline tests with equal slots and known demands.

| Nodes | Best direct | Theorem 1 | Fixed mesh with optimized routes | Default | With `--optimize` |
|---:|---:|---:|---:|---:|---:|
| 16 | 66.56% | 63.09% | 84.11% | 90.50% | **95.15%** |
| 32 | 67.67% | 64.90% | 83.97% | 91.50% | **95.58%** |
| 64 | 68.72% | 65.79% | 84.02% | 91.50% | **95.71%** |

Each row reports medians over ten dense matrices with equal input and output loads. The paper's stress table on page 6 shows a different third column, the tuned uniform construction (71.98%, 73.81% and 74.93%), from [benchmarks/README.md](benchmarks/README.md). Full service would consume every slot before allowing any extra hops. This makes the test more demanding than the historical replays below. Theorem 1 gives a worst-case floor. The planner also tunes that construction and compares it with other feasible schedules.

The finer search improved **26 of 30** balanced cases. In sample 8 at 64 nodes, greedy packing failed at 90% and 91% but succeeded at 92%. The planner now tries every whole percentage from 100 down to 75 while it can improve the current result. Use `--coarse` to trade fewer attempts for the original search. We selected the finer search after inspecting the original results.

[All 63 synthetic results](benchmarks/results.csv) include 30 perturbed matrices and three uniform cases. In the CSV, `chosen` and `rate` describe the original planner, and `finer_search` gives the new default. Both schedules pass the integer checker and the two-batch simulator. Reproduce from the repository root with Python 3.12.

~~~sh
python3 -I benchmarks/checks.py .
python3 -I benchmarks/audit.py . > reproduced.csv
cmp benchmarks/results.csv reproduced.csv
~~~

## Traffic replay results

![Mean service increased from 79.68% to 100% on Abilene and from 66.00% to 100% on GÉANT in offline replays.](figures/replay.png)

[Regenerate both figures](figures/draw.py) with `python3 figures/draw.py` and Matplotlib.

### Reproduce the two replay sets

~~~sh
python3 -I replay.py cache --download --save certificates --csv rerun.csv
python3 -I check.py certificates/Abilene-1.json certificates/Abilene-1-plan.json
~~~

The download flag fetches the specific original YATES and GÉANT files from GitHub at the commits listed in the paper. All Git blob digests are verified before processing. Raw external data is not bundled. Prepopulate the cache from those commits to work offline, preserving basenames and byte content, and omit the download flag. The reference table in replay.csv is included. The replay script verifies every plan, creates a calendar, and checks all deliveries. It preserves the diagonal and rounds to the nearest bit/s with ties to even. Snapshot IDs are one-based line numbers for Abilene and HH-MM on 2005-01-01 for GÉANT. The historical demands are applied to a hypothetical reconfigurable fabric. Each matrix is observed in advance, with a separate plan and repeated unchanged. The test does not use either original physical topology.

| Workload | Cases | Best direct, mean | Plan, mean | Mean volume sent via relays |
|---|---:|---:|---:|---:|
| YATES Abilene, 12 nodes | 36 | 79.68% | 100% | 1.92% |
| GÉANT, 23 nodes | 12 | 66.00% | 100% | 2.04% |

The [fixed biased mesh](https://doi.org/10.1109/INFCOM.2005.1498452) also served all 48 snapshots with optimized two-hop routes. Its minimum mean relayed shares were **12.91% on Abilene and 30.20% on GÉANT**, compared with 1.92% and 2.04% for the planner. The optional mode keeps those full-service plans. These comparisons measure relayed volume under the model. Hardware latency, energy savings and reconfiguration costs remain unmeasured.

The packing rule was adjusted on Abilene to defer diagonal tails so they cannot strand capacity on self-loops. It was unchanged for GÉANT.

## Evidence and limitations

The 13,898 verified candidate certificates come from 2,589 input and slot-budget cases, including all nonzero binary three-node matrices at three budgets, every nonzero two-node matrix with entries 0 through 3 at two budgets, skewed loads, random loads and large integers. The tests reject nine deliberate corruptions. These finite checks do not prove a worst-case theorem.

The model assumes divisible traffic, a known stable matrix, lossless buffers, full-duplex endpoints, arbitrary permutations and equal usable slot durations. Reconfiguration overhead, prediction error, latency, packet quantization and reordering are outside the guarantee. The explicit uniform route output can grow cubically. Evaluate on your own demand matrix, check relay memory, and account for the slot duty cycle before considering a deployment. There is no hardware benchmark here.

The included paper and proofs are research drafts, prepared with AI assistance. Independent review is pending. The predecessor is Bentert, Avin and Schmid, [PODC 2026](https://doi.org/10.1145/3796701.3815941), [full paper](https://arxiv.org/abs/2605.04699). The source builds with two runs of `pdflatex two-hop.tex` in the paper directory on TeX Live with Latin Modern and TikZ.

## Cite

*Two-hop routing on reconfigurable switches*. Nicholas Perry, 2026. Zenodo, [doi:10.5281/zenodo.25202405](https://doi.org/10.5281/zenodo.25202405). This DOI resolves to the latest version.

The companion paper is *The complexity of demand-aware throughput*, Zenodo, [doi:10.5281/zenodo.25202426](https://doi.org/10.5281/zenodo.25202426).

## Variable-duration switch calendars

[Reconfiguration costs](research/reconfiguration/) treats global switch pauses, variable state durations and cross-cycle relay buffers. It includes exact intermediate optima, a factor-two guarantee for positive circulant demand and a uniform gap below 0.198% on shift64. The original equal-slot model remains separate.
