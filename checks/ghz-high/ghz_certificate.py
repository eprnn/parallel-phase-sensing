"""Exact all-block-size GHZ comparison at the two registered losses."""

from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path


SPEC_HASH = "070be45b82bf71117b0357186b73b6457d42e2ce096db54963e41277f6bcfd89"
LOSSES = Fraction(1, 2), Fraction(51, 100)
TAIL_START = 16
ROOT_SCALE = 10 ** 24
DECIMALS = 18


def optimized_bounds(p, m):
    eta_power = (1 - p) ** m
    excited_return = eta_power + p ** m
    root = isqrt(excited_return.numerator * ROOT_SCALE ** 2 // excited_return.denominator)
    root_lower = Fraction(root, ROOT_SCALE)
    root_upper = Fraction(root + 1, ROOT_SCALE)
    assert root_lower ** 2 <= excited_return < root_upper ** 2
    q_lower, q_upper = 1 / (1 + root_upper), 1 / (1 + root_lower)
    scale = 4 * m * eta_power
    return (scale * q_lower ** 2, scale * q_upper ** 2), (q_lower, q_upper)


def decimal_bound(value, upper=False):
    numerator = value.numerator * 10 ** DECIMALS
    denominator = value.denominator
    units = -(-numerator // denominator) if upper else numerator // denominator
    whole, rest = divmod(units, 10 ** DECIMALS)
    return f"{whole}.{rest:0{DECIMALS}d}"


def interval(bounds):
    lower, upper = bounds
    return f"[{decimal_bound(lower)}, {decimal_bound(upper, upper=True)}]"


def main():
    spec = Path(__file__).with_name("RELEASE-SPEC.md")
    assert sha256(spec.read_bytes()).hexdigest() == SPEC_HASH
    print(f"Sanitized release specification SHA256 {SPEC_HASH}")
    print(f"Exact rational prefix m=1..{TAIL_START-1}; monotone tail m>={TAIL_START}.")
    print(f"Intervals have {DECIMALS} outward decimal places.")
    for p in LOSSES:
        eta = 1 - p
        benchmark = eta / p
        assert eta * (TAIL_START + 1) < TAIL_START
        tail_cap = 4 * TAIL_START * eta ** TAIL_START
        rows = {m: optimized_bounds(p, m) for m in range(1, TAIL_START)}
        size = max(rows, key=lambda m: rows[m][0][0])
        bounds, q_bounds = rows[size]
        competitors_cap = max(tail_cap, *(row[0][1] for m, row in rows.items() if m != size))
        assert competitors_cap < bounds[0] <= bounds[1] < benchmark
        print(f"p={p}, eta/p={benchmark}")
        print(f"  Tail cap {decimal_bound(tail_cap, upper=True)}")
        print(f"  Unique maximizing block size m={size}")
        print(f"  Maximum all-start QFI/qubit {interval(bounds)}")
        print(f"  Optimal excited population {interval(q_bounds)}")
        print(f"  Every other size <= {decimal_bound(competitors_cap, upper=True)}")
        print(f"  At least {decimal_bound(benchmark - bounds[1])} below eta/p.")


if __name__ == "__main__":
    main()
