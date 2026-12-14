# Benchmark details

Ten dense matrices per size start with ones and add $3n$ independently shuffled permutation matrices with integer weights drawn from 1 through 100. Every row and column has identical load. The table gives medians of per-instance percentages. Direct is the exact single-hop optimum. Tuned uses the deterministic construction's topology with its reserve search. Planner includes packing. Fine also tests every whole percentage from 100 down to 75 above the incumbent, skipping provably impossible rates.

| Nodes | Direct | Theorem 1 | Tuned | Planner | Fine | Upper bound |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 66.56 | 63.09 | 71.98 | 87.50 | 90.50 | 95.78 |
| 32 | 67.67 | 64.90 | 73.81 | 90.00 | 91.50 | 95.85 |
| 64 | 68.72 | 65.79 | 74.93 | 90.00 | 91.50 | 95.88 |

The untuned guarantee beats direct service in one of these 30 cases. The tuned construction beats it in all 30. The finer search improves 26 of 30 balanced cases. At 64 nodes, sample 8 improves from $115207/153416$ (75.09%) to 92%. Greedy packing fails at 90% and 91% on this same input. A failure cannot justify rejecting higher rates. The added attempts cost computation. Their value for live scheduling remains unmeasured.

The CSV includes 30 paired variants with each entry multiplied independently by a random integer from 80 through 100, plus three uniform matrices. The finer grid improved 23 of the 30 perturbed cases and two of the three uniform cases. The samples are synthetic, the grid was tried after observing the initial results, and the simulations assume static demand and ideal slots.

## How the upper bounds work

At a fixed rate, consider a single row of requested volumes. A direct slot can serve at most one unit. The best use of its $d$ slots is to cover every whole unit first, then the largest fractional parts. Sum the remaining amounts over all rows. Repeat for columns and take the larger total. At least this much volume must travel an extra hop. If demand plus this lower bound exceeds $nd$, the rate is impossible, even allowing longer paths. The minimal remainder is nondecreasing because it minimizes a nondecreasing function over the same finite set of slot assignments. The CSV reports a conservative upper bound using a grid spacing of one millionth. The argument applies here to the balanced inputs.

**Uniform traffic admits an exact answer.** For $M_{ij}=1/n$, $d=2n-1$, put $x=t/n$. Each row has a cell of capacity at most one. For $x\ge1$, the extra hop volume is at least $n(x-1)$, giving $nx+(x-1)\le d$. Equality is attainable. Set each diagonal capacity to one and each other capacity to two. Serve $x=2n/(n+1)$ directly on every cross pair. Each self-demand uses one loop and sends $1/(n+1)$ through each other node and back. Each cross arc carries $x+2/(n+1)=2$. The exact optimum is therefore $2n^2/((n+1)(2n-1))$, or 99.24% at 64 nodes. The checker verifies these schedules.

