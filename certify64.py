"""Reproduce the shift64 certificate with the released planner and exact arithmetic.

Run python3 -I certify64.py from the repository root. No optional solver is used.
"""
from fractions import Fraction as F
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def row_limit(weights, degree, rate):
    """Best direct volume in one row, ignoring column restrictions.

    A cell earns one unit per full slot of demand, then its fractional
    remainder once, then zero. The best d increments give an upper bound
    even when no joint allocation realizes all the best rows at once.
    """
    wanted = [degree*rate*w/sum(weights) for w in weights]
    full = sum(x//1 for x in wanted)
    require(full <= degree, 'rate is above one')
    tails = sorted((x % 1 for x in wanted), reverse=True)
    return full + sum(tails[:degree-full])


def certificate(w, plan):
    n, d = 64, 127
    expected = [[0 if i == j else 3906 if j == (i+1)%n else 1
                 for j in range(n)] for i in range(n)]
    require(w == expected, 'expected the published 64-node cyclic traffic')
    require(plan['degree'] == d, 'expected 127 slots')
    # build and simulate both verify all slot, degree, delivery and load counts.
    dispatch = runpy.run_path(str(ROOT/'dispatch.py'))
    dispatch['simulate'](w, plan, dispatch['build'](w, plan))
    achieved = F(plan['rate'])
    require(achieved == F(20, 21), 'the published planner rate changed')

    # A unit carried indirectly uses at least two hops, even if arbitrary
    # paths are allowed. Above this trial rate the total demand grows twice
    # as fast as the most the direct upper bound could grow.
    ceiling = F(3968, 4027)
    direct = sum(row_limit(row, d, ceiling) for row in w)
    minimum_hops = 2*n*d*ceiling-direct
    require(minimum_hops == n*d, 'upper bound does not exhaust the hop budget')
    ratio = achieved/ceiling
    require(ratio == F(20135, 20832) and ratio > F(9665, 10000),
            'incorrect fraction of optimum')
    return dict(nodes=n, slots=d, planner=plan['method'], rate=str(achieved),
                direct_only_rate=plan['best_direct'], upper_bound=str(ceiling),
                direct_volume_bound=str(direct), required_hops=str(minimum_hops),
                capacity=n*d, fraction_of_optimum_at_least=str(ratio),
                percent_of_optimum_at_least='96.65', calendar_verified=True)


if __name__ == '__main__':
    w = json.loads((ROOT/'examples'/'shift64.json').read_text(encoding='utf-8'))
    solve = runpy.run_path(str(ROOT/'plan.py'))['solve']
    print(json.dumps(certificate(w, solve(w)), indent=2))
