"""Fixed workload order. Newly generated workloads use zero diagonal."""
import random
import runpy
from pathlib import Path
from types import SimpleNamespace

here = Path(__file__).resolve().parent
repo = here.parent
plan = SimpleNamespace(**runpy.run_path(str(repo/'plan.py')))
dispatch = SimpleNamespace(**runpy.run_path(str(repo/'dispatch.py')))

def original(n, seed, kind):
    w = [[1]*n for _ in range(n)]
    if kind == 'uniform':
        return w
    rng = random.Random(20261213 + 1000*n + seed)
    for _ in range(3*n):
        perm = list(range(n))
        rng.shuffle(perm)
        weight = rng.randint(1,100)
        for i,j in enumerate(perm):
            w[i][j] += weight
    if kind == 'tilted':
        w = [[v*rng.randint(80,100) for v in row] for row in w]
    return w

def fresh(n, seed, heavy):
    rng = random.Random(791927 + 3000*n + 100*int(heavy) + seed)
    w = [[int(i != j) for j in range(n)] for i in range(n)]
    for step in range(3*n + int(heavy)):
        perm = list(range(n))
        while any(i == j for i, j in enumerate(perm)):
            rng.shuffle(perm)
        # In heavy traffic one derangement carries exactly 4/5 of each line.
        weight = rng.randint(1,100) if step < 3*n else 4*sum(w[0])
        for i,j in enumerate(perm):
            w[i][j] += weight
    assert all(sum(x)==sum(w[0]) for x in plan.lines(w))
    return w

def cases(cache):
    for kind in ['balanced','fresh','heavy','uniform','tilted']:
        for n in (16,32,64):
            for seed in range(1 if kind=='uniform' else 5 if kind in ('fresh','heavy') else 10):
                w = (fresh(n,seed,kind=='heavy') if kind in ('fresh','heavy')
                     else original(n,seed,kind))
                yield kind, str(seed), w
    if cache is not None:
        yield from runpy.run_path(str(repo/'replay.py'))['matrices'](Path(cache),False)
