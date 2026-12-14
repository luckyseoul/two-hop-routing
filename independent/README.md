# Independent checks

Written separately from the planner and its tests. Each script reruns with `python3 -I <script>` from
this folder and writes the matching `.txt` file's contents to standard output.

| Script | Checks |
| --- | --- |
| bounds.py | Exact rationals: the page 1 table, the gain (n − 2)/d², the 5/8 and 2/3 claims, d = 132 at n = 64, the 70.225% constants, slack formulas, the threshold n ≥ 3.73 × 10¹⁵, and the overlap lemma on a 400 × 400 grid. Needs SymPy. |
| shift64.py | Rebuilds the 64-node schedule from the paper's description, checks every arc load exactly, and computes the ceiling 3968/4027 with its own max-cost flow (ceiling.py). Needs NetworkX; the final LP line needs SciPy. |
| theorem1_small.py | MILP two-hop optimum over all d-regular topologies (milp.py) against Theorem 1 on small random matrices, and the n = 2 guarantee 1 − 1/(2d). Needs SciPy. |

Tested with Python 3.12, NumPy 2.3.5, SciPy 1.18.1, NetworkX and SymPy from PyPI.
