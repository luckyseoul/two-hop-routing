"""Check a routing certificate with integer loads and exact rational rates.

Run with python3 -I check.py input.json plan.json. No planner imports required.
"""

import argparse
from fractions import Fraction
import json
import sys


def _require(test, message):
    if not test:
        raise ValueError(message)


def _matrix(a, n, name):
    _require(isinstance(a, list) and len(a) == n, f"{name} must have {n} rows")
    for i, row in enumerate(a):
        _require(isinstance(row, list) and len(row) == n,
                 f"{name}[{i}] must have {n} entries")
        _require(all(type(v) is int and v >= 0 for v in row),
                 f"{name}[{i}] must contain nonnegative integers")
    return a


def _peak(a):
    return max(max(map(sum, a)), max(map(sum, zip(*a))))


def _positive_integer(plan, key):
    v = plan.get(key)
    _require(type(v) is int and v > 0, f"{key} must be a positive integer")
    return v


def _rate(plan, key):
    value = plan.get(key)
    _require(isinstance(value, str), f"{key} must be a fraction string")
    try:
        result = Fraction(value)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError(f"Invalid fraction in {key}") from exc
    _require(result > 0, f"{key} must be positive")
    return result


def _check_direct_optimum(w, d, peak, rate):
    # A single-hop topology needs ceil(rate*d*w_ij/peak) parallel arcs.
    # If no line exceeds d, pair the row and column deficits to pad to d.
    # Immediately above the candidate, each positive cell needs floor+1.
    factor = rate * d / peak
    p, q = factor.numerator, factor.denominator
    at = [[(p * x + q - 1) // q for x in row] for row in w]
    above = [[p * x // q + 1 if x else 0 for x in row] for row in w]
    _require(_peak(at) <= d, "best_direct is infeasible")
    _require(_peak(above) > d, "best_direct can be increased")


def verify(w, plan):
    """Return True on success. Raise ValueError on the first certificate error."""
    _require(isinstance(w, list) and len(w) >= 2, "Need at least two nodes")
    n = len(w)
    _matrix(w, n, "input")
    peak = _peak(w)
    _require(peak > 0, "Input demand cannot be all zero")
    _require(isinstance(plan, dict), "Plan must be a JSON object")
    d = _positive_integer(plan, "degree")
    _require(d > n, "degree must exceed the number of nodes")
    units = _positive_integer(plan, "units")
    multiplier = _positive_integer(plan, "multiplier")
    _require(_rate(plan, "rate") == Fraction(multiplier * peak, units * d),
             "Claimed rate does not match normalized demand")
    _check_direct_optimum(w, d, peak, _rate(plan, "best_direct"))

    capacity = _matrix(plan.get("capacity"), n, "capacity")
    _require(all(sum(row) == d for row in capacity) and
             all(sum(col) == d for col in zip(*capacity)),
             "Every capacity row and column must sum to degree")
    slots = plan.get("slots")
    _require(isinstance(slots, list) and len(slots) == d,
             "Expected one permutation per slot")
    realized = [[0] * n for _ in range(n)]
    for k, perm in enumerate(slots):
        _require(isinstance(perm, list) and len(perm) == n and
                 all(type(j) is int and 0 <= j < n for j in perm) and
                 len(set(perm)) == n, f"Slot {k} is not a permutation")
        for i, j in enumerate(perm):
            realized[i][j] += 1
    _require(realized == capacity, "Slot counts disagree with capacity")

    direct = _matrix(plan.get("direct"), n, "direct")
    load = [row[:] for row in direct]
    unmet = [[multiplier * x - y for x, y in zip(row, assigned)]
             for row, assigned in zip(w, direct)]
    _require(all(min(row) >= 0 for row in unmet), "Direct flow exceeds demand")
    routes = plan.get("routes")
    _require(isinstance(routes, list), "routes must be a list")
    for k, route in enumerate(routes):
        _require(isinstance(route, list) and len(route) == 4 and
                 all(type(v) is int for v in route),
                 f"Route {k} must contain four integers")
        i, h, j, amount = route
        _require(0 <= i < n and 0 <= h < n and 0 <= j < n and amount >= 0,
                 f"Invalid node or amount in route {k}")
        unmet[i][j] -= amount
        load[i][h] += amount
        load[h][j] += amount  # Even a repeated loop consumes both legs.

    for i in range(n):
        for j in range(n):
            _require(unmet[i][j] == 0, f"Incorrect flow from {i} to {j}")
            _require(load[i][j] <= units * capacity[i][j],
                     f"Overloaded arc from {i} to {j}")
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="JSON demand matrix")
    parser.add_argument("plan", help="JSON routing certificate")
    args = parser.parse_args()
    try:
        with open(args.input, encoding="utf-8") as f:
            w = json.load(f)
        with open(args.plan, encoding="utf-8") as f:
            plan = json.load(f)
        verify(w, plan)
    except (OSError, ValueError) as exc:
        print(f"FAIL — {exc}", file=sys.stderr)
        return 1
    print(f"PASS  n={len(w)}  d={plan['degree']}  rate={plan['rate']}  "
          f"best_direct={plan['best_direct']}  routes={len(plan['routes'])}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
