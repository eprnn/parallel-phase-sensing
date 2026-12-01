"""Exact all-size certificate for the registered fixed-p GHZ blocks."""

from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path


SPEC_HASH = "9e69aeb3e25205ecc5224ea2ac92c5464a490459e4d2df42d67bd1df542c7a31"
TAIL_START = 32
ETA = Fraction(9, 10)
P = 1 - ETA
ROOT_SCALE = 10 ** 24
DECIMALS = 18


def sqrt_bounds(value):
    root = isqrt(value.numerator * ROOT_SCALE ** 2 // value.denominator)
    lower = Fraction(root, ROOT_SCALE)
    upper = Fraction(root + 1, ROOT_SCALE)
    assert lower ** 2 <= value < upper ** 2
    return lower, upper


def decimal_bound(value, upper=False):
    numerator = value.numerator * 10 ** DECIMALS
    denominator = value.denominator
    units = -(-numerator // denominator) if upper else numerator // denominator
    whole, rest = divmod(units, 10 ** DECIMALS)
    return f"{whole}.{rest:0{DECIMALS}d}"


def decimal_interval(bounds):
    lower, upper = bounds
    return f"[{decimal_bound(lower)}, {decimal_bound(upper, upper=True)}]"


def certify_winner(rows, tail_cap):
    size = max(rows, key=lambda m: rows[m][0])
    lower, upper = rows[size]
    competitors_cap = max(tail_cap, *(hi for m, (_, hi) in rows.items() if m != size))
    assert competitors_cap < lower <= upper < 9
    return size, (lower, upper), competitors_cap


def main():
    spec = Path(__file__).with_name("RELEASE-SPEC.md")
    assert sha256(spec.read_bytes()).hexdigest() == SPEC_HASH
    balanced, optimized, population = {}, {}, {}
    for m in range(1, TAIL_START):
        survived, all_decayed = ETA ** m, P ** m
        square_root_lower, square_root_upper = sqrt_bounds(survived + all_decayed)
        q_lower = 1 / (1 + square_root_upper)
        q_upper = 1 / (1 + square_root_lower)
        population[m] = q_lower, q_upper
        balanced_value = 2 * m * survived / (1 + survived + all_decayed)
        balanced[m] = balanced_value, balanced_value
        optimized[m] = 4 * m * survived * q_lower ** 2, 4 * m * survived * q_upper ** 2

    # 4m eta^m bounds both families and falls once eta*(m+1)/m < 1.
    assert ETA * (TAIL_START + 1) < TAIL_START
    tail_cap = 4 * TAIL_START * ETA ** TAIL_START
    print(f"Sanitized release specification SHA256 {SPEC_HASH}")
    print("Fixed p=1/10. Values are QFI per physical qubit, using all starts.")
    print(f"Verified the exact prefix m=1..{TAIL_START-1}.")
    print(f"Monotone upper bound for m>={TAIL_START}: {decimal_bound(tail_cap, upper=True)}")
    for label, rows in (("Balanced", balanced), ("Population-optimized", optimized)):
        m, interval, competitors_cap = certify_winner(rows, tail_cap)
        print(f"{label} unique maximizing size m={m}, maximum {decimal_interval(interval)}")
        print(f"  Every other size <= {decimal_bound(competitors_cap, upper=True)}")
        if label == "Population-optimized":
            print(f"  Maximizing excited population {decimal_interval(population[m])}")
        print("  Strictly below 9.")


if __name__ == "__main__":
    main()
