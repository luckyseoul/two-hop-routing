# Two-hop switch calendars with a cost per change

**Result.** For a class of dense traffic matrices, an intermediate number of switch states is provably optimal. The class includes infinitely many network sizes. For every positive circulant demand matrix with zero diagonal, the supplied scheduler guarantees a period at most twice optimal. On the existing 64-node synthetic example, a stronger certificate puts the period within **0.198% of optimum for every delay**. The ratio compares mathematical schedules. No switch was benchmarked.

## Reproduce

Python 3.10+ with the standard library suffices. Run from this directory with assertions enabled.

~~~sh
python3 -B verify.py | diff -u results.txt -
~~~

To use the planner, supply the path to a JSON demand matrix and the reconfiguration delay in the time needed to send one volume unit. For example, in a shell where TWO_HOP points to a checkout of [two-hop-routing](https://github.com/luckyseoul/two-hop-routing), run

~~~sh
python3 -B switch.py "$TWO_HOP/examples/shift64.json" 2 --export calendar.json
~~~

The CLI accepts a square circulant matrix with at least four rows, a zero diagonal and strictly positive off-diagonal entries. The export contains a list of permutations (indexed by source), their durations, and routes in the form [source, destination, volume, state indices]. Volumes and durations are exact rational strings. For two-leg routes, transmit the second leg in the next cycle. Reserve the indicated full amount on each leg every cycle. Use separate old and new relay queues. The checker reconstructs the delivered traffic and verifies every state and port against its duration.

## Model

A single switch connects each node to at most one outgoing and one incoming neighbor simultaneously. Each active permutation has unit rate per port and may run for an arbitrary duration. A change incurs a global idle interval of length δ ≥ 0, including wraparound. Requests repeat once per cycle, use at most two hops, and may be split. Relay buffers can hold traffic across cycles. We minimize the steady-state cycle period. First-batch drain time, bounded buffers, partial reconfiguration and dynamic arrivals are outside the model.

Unlike the [existing equal-slot planner](https://github.com/luckyseoul/two-hop-routing), this formulation chooses how long each permutation runs. Its guarantee cannot be substituted for an equal-slot throughput bound.

## 1. Lower bound against unrestricted schedules

Assume n ≥ 4 and a common sorted list of positive off-diagonal demands per row, w₁ ≥ … ≥ wₙ₋₁. Let W be their sum. Let r be the smallest integer satisfying r² + r ≥ n − 1. If a schedule uses k distinct states, each source reaches at most k destinations in one hop and k² in two, hence k ≥ r ≥ 2. Each row must relay at least the volume beyond its k largest entries. Counting all transmissions and dividing by n gives the active-time lower bound W + ∑_{i>k} wᵢ. A cyclic calendar incurs at least k changes, even with repeated states. Thus every period is bounded below by

    L(δ) = min_{r ≤ k ≤ n−1} [W + sum_{i>k} wᵢ + kδ]
         = W + rδ + sum_{i>r} min(wᵢ,δ).

Counts above n−1 cannot lower this bound. Increasing k by one changes the linear expression by δ − wₖ₊₁. A minimizing count is the larger of r and the number of entries strictly above δ.

## 2. When the bound is attained

Index nodes by elements of a finite group G. Each nonidentity label s represents the permutation x → xs. Give every such edge a demand w(s). A set S of labels covers the group in two hops if every nonidentity label is in S or is the ordered product of two elements of S. For each missing label choose one such factorization once, shared by every source.

**Construction.** Send the chosen labels directly. For missing label st, send x → xs → xst. Give each state its own direct demand plus one copy of the demand for each appearance in a factorization, counting repetitions. Right multiplication permutes the sources, so the second leg loads every port of its state equally. This realizes period

    W + sum_{s outside S} w(s) + |S|δ.

Consequently, if a minimizing top-k set covers in two hops, this schedule is globally optimal, even against non-group permutations and split flows. If a top-r set covers, every larger prefix covers and the full lower envelope is attained at all delays.

### An infinite family with all intermediate counts

For any prime power q ≥ 3 use the q(q−1) affine maps f(z) = az + b over the field of q elements, a nonzero. Group multiplication is composition, with (st)(z) = s(t(z)). Let the q−1 maps with b = 1 be the heaviest labels. These are exactly the maps sending 0 to 1. For any other map f, take s(z) = (f(0)−1)z + 1. Then s(1) = f(0), so t = s⁻¹f sends 0 to 1, and f = st. The count lower bound is r = q−1 since (q−2)(q−1) < n−1 ≤ q(q−1). This proves exactness for every δ. With strictly decreasing weights, each intermediate count k wins strictly for wₖ₊₁ < δ < wₖ.

The code checks prime q = 3, 5 and 7 by explicit integer arithmetic. For q = 3 and weights 5,4,3,2,1 in label order the complete frontier is

| States | Active | Period at δ = 2.5 |
|---:|---:|---:|
| 2 | 21 | 26 |
| 3 | 18 | **25.5** |
| 4 | 16 | 26 |
| 5 | 15 | 27.5 |

For the four-node pilot, shifts 1,2 already cover shift 3. With weights 3,2,1 the frontier is (7 active, 2 changes) and (6 active, 3 changes). The lower bound proves the fractional result. An independent integer search tests every pair of permutations, positive integer durations up to total 7 and all feasible direct/relay splits.

## 3. A factor of two for arbitrary full circulant demand

Take G to be integers modulo n. Form the set B of shifts 1 through r and all positive multiples of r+1 smaller than n. Since n−1 ≤ r(r+1), its size is at most 2r. Division with remainder expresses every shift in one or two elements of B.

Use S = B ∪ {s with w(s) > δ}. Relative to the unconstrained expression U = W + ∑ min(wᵢ,δ), forcing B costs at most 2rδ. If V is the sum of min(wᵢ,δ) over the first r entries, then L = U + rδ − V. Thus the constructed period is at most L + rδ + V ≤ 2L because V ≤ W and L ≥ W + rδ. The code also checks the top-k candidate and takes the cheaper feasible calendar. This argument allows arbitrary ordering of weights on cyclic shifts. It does not assume every circulant has an optimal cyclic calendar.

## 4. Existing 64-node benchmark

The [source matrix](https://github.com/luckyseoul/two-hop-routing/blob/main/examples/shift64.json) was checked against the formula below, Git blob d9e0ff416b8f5b4325521cc78064ae050e6cbe30. The test regenerates it from that formula. Each source sends 3,906 units to its cyclic successor and one to each of 62 other remote nodes. W = 3,968 and r = 8. The lower bound is 3,968 + 63δ through δ = 1 and 4,023 + 8δ thereafter.

| Calendar | Period | Lowest among these candidates |
|---|---:|---:|
| All direct | 3,968 + 63δ | 0 to 1 |
| Twelve shifts | 4,019 + 12δ | 1 to 3 |
| Eight de Bruijn permutations | 4,031 + 8δ | 3 and above |

The twelve shifts {1,8,14,16,20,28,29,30,33,38,54,61} cover the remaining 51 by pair sums mod 64. The verifier constructs each path. For the eight-state construction label nodes (a,b) over eight symbols. Use edges (a,b) → (b,c). A single state carries the successor cycle on the 64 nodes. The explicit transition sends (a,b) to (b,a+1 mod 8) for b ≠ 0 and to (0,σ(a)) otherwise, where σ has values [4,3,1,2,5,6,7,0]. Direct iteration checks that this is a single orbit. The second state reverses coordinates. The two are edge-disjoint. The remaining six regular bipartite matchings are extracted by augmenting paths.

Send the extra 3,905 units directly on the successor cycle. For the unit background, use (a,b) → (b,c) → (c,d) and omit self hops. Each arc participates in at most eight first legs and eight second legs. For reversal arcs (a,b) → (b,a), one candidate of each type is self-demand and disappears. Hence durations 3,921, 14, and six times 16 suffice. The load checker confirms them exactly.

Choosing the best of the three candidates gives period P. The excess over L is zero through δ = 1, then 4(δ−1) until δ = 3, then 8. The ratio peaks at δ = 3 where P/L = 4,055/4,047. Since L ≤ optimum, the stated uniform guarantee follows. Only the first segment is proved optimal here. At δ = 100 the eight-state schedule takes 4,831 against 10,268 for all-direct, a modeled reduction of 52.95%.

## Literature and limits

The Kautz/Cayley representation is established graph theory. See [The Cayley Digraph Associated to the Kautz Digraph](https://combinatorialpress.com/ars-articles/volume-094-ars-articles/the-cayley-digraph-associated-to-the-kautz-digraph/). Related switch research includes [Cerberus](https://people.csail.mit.edu/ghobadi/papers/cerberus_sigmetrics_2022.pdf), [Revisiting Bruck](https://schmiste.github.io/hotoptics26bruck.pdf) on all-to-all phase costs and [Spectra](https://arxiv.org/abs/2603.07373) on parallel switches. These citations delimit nearby work. Publication priority for the weighted calendar results has not been established.
