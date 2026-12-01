"""Replay the frozen pair observable certificate with outward-rounded FLINT Arb."""

from hashlib import sha256
from math import comb
from pathlib import Path

import flint
from flint import arb, ctx


SPEC_HASH = "1158f8730fcdedaedacc4bd493a63088f1b098286e9e8df2cc4549d7fceba6d1"
DIGITS = 18
ROWS = (
    ("anchor", 100, 1, 10),
    ("anchor", 200, 1, 10),
    ("anchor", 500, 1, 10),
    ("untested anchor size", 216, 1, 10),
    ("physical holdout", 125, 1, 8),
    ("boundary control", 216, 1, 2),
)


def squeezed_spin(n):
    """Return squared polarization and the smaller transverse covariance."""
    alpha = 1 / arb(n).root(3) ** 2  # alpha = mu/2
    x = alpha.sin() ** 2
    c = 1 - x
    m = n - 2
    vz = arb(n) / 4
    # 1 - cos(2 alpha)^m = (c+x)^m - (c-x)^m.
    odd_tail = sum(comb(m, k) * c ** (m - k) * x ** k
                   for k in range(3, m + 1, 2))
    d = n * (n - 1) * (m * c ** (m - 1) * x + odd_tail) / 4
    cov_sq = (arb(n * (n - 1)) / 4) ** 2 * x * c ** m
    trace = 2 * vz + d
    gap = (d ** 2 + 4 * cov_sq).sqrt()
    # Expand the determinant before subtracting its two leading terms.
    det = vz ** 2 * (1 + (n - 1) * (
        c ** (m - 1) * x * ((m + 1) * x - 1) + odd_tail))
    vmin = det / ((trace + gap) / 2)
    assert vmin > 0
    return c ** (n - 1), vmin


def moments(n, p, u, polarization_sq, vmin):
    eta = 1 - p
    slope = n * eta * polarization_sq.sqrt()
    noise = p / 4 - p ** 2 * u * (1 - u) / 2
    variance = eta ** 2 * vmin + n * noise
    assert variance > 0
    return slope, variance, slope ** 2 / (2 * n * variance)


def checked_moments(n, p_numerator, p_denominator, u_numerator, spin):
    primary = moments(n, arb(p_numerator) / p_denominator,
                      arb(u_numerator) / 100, *spin)
    with ctx.workprec(300):
        p, u = arb(p_numerator) / p_denominator, arb(u_numerator) / 100
        eta = 1 - p
        alpha = (arb(n).log() * (-arb(2) / 3)).exp()
        vz = arb(n) / 4
        vy = vz + (arb(n * (n - 1)) / 8) * (1 - (2 * alpha).cos() ** (n - 2))
        covariance = (arb(n * (n - 1)) / 4) * alpha.sin() * alpha.cos() ** (n - 2)
        vmin = (vy + vz - ((vy - vz) ** 2 + 4 * covariance ** 2).sqrt()) / 2
        up, down = p * u, p * (1 - u)
        slope = n * eta * alpha.cos() ** (n - 1)
        diagonal = arb(n) * ((1 - up) ** 2 + up ** 2 + (1 - down) ** 2 + down ** 2) / 8
        variance = eta ** 2 * (vmin - vz) + diagonal
        reference = slope, variance, slope ** 2 / (2 * n * variance)
        assert all(ball.contains(check) for ball, check in zip(primary, reference))
    return primary


def decimal_endpoint(value, lower):
    scaled = value * 10 ** DIGITS
    edge = scaled.lower().floor() if lower else scaled.upper().ceil()
    signed = edge.unique_fmpz()
    assert signed is not None
    signed = int(signed)
    whole, fractional = divmod(abs(signed), 10 ** DIGITS)
    return f"{'-' if signed < 0 else ''}{whole}.{fractional:0{DIGITS}d}"


def decimal_interval(value):
    return f"[{decimal_endpoint(value, True)}, {decimal_endpoint(value, False)}]"


def main():
    spec = Path(__file__).with_name("RELEASE-SPEC.md")
    assert sha256(spec.read_bytes()).hexdigest() == SPEC_HASH
    ctx.prec = 220
    print(f"Sanitized release specification SHA256 {SPEC_HASH}")
    print(f"python-flint {flint.__version__}, FLINT Arb precision {ctx.prec} bits")
    print(f"Decimal interval endpoints rounded outward at {DIGITS} places.")
    print("B = (slope)^2 / (variance * N), N = 2n, at theta = 0.")
    cold = {}
    spin = {}
    passing = []
    for label, n, numerator, denominator in ROWS:
        benchmark = arb(denominator - numerator) / numerator
        if n not in spin:
            spin[n] = squeezed_spin(n)
        slope, variance, bound = checked_moments(n, numerator, denominator, 0, spin[n])
        cold[n, numerator, denominator] = bound
        margin = bound - benchmark
        assert margin > 0 or margin < 0
        passed = margin > 0
        if passed:
            passing.append((2 * n, numerator, denominator))
        print(f"{label}: n={n}, N={2*n}, p={numerator}/{denominator}, u=0")
        print(f"  slope {decimal_interval(slope)}")
        print(f"  variance {decimal_interval(variance)}")
        print(f"  B {decimal_interval(bound)}")
        print(f"  B - eta/p {decimal_interval(margin)} {'PASS' if passed else 'FAIL'}")

    anchor_passing = [N for N, a, b in passing if (a, b) == (1, 10)]
    under_1000 = any(N < 1000 for N in anchor_passing)
    print(f"Passing tested count under 1000 at p=1/10: {'YES' if under_1000 else 'NO'}")
    print(f"Smallest passing tested count at p=1/10: {min(anchor_passing, default=None)}")
    print(f"Smallest passing tested zero-temperature count: "
          f"{min((r[0] for r in passing), default=None)}")

    for n in (100, 200, 500):
        slope, variance, bound = checked_moments(n, 1, 10, 1, spin[n])
        gain = bound - cold[n, 1, 10]
        assert gain > 0 or gain < 0
        print(f"thermal: n={n}, N={2*n}, p=1/10, u=1/100")
        print(f"  slope {decimal_interval(slope)}")
        print(f"  variance {decimal_interval(variance)}")
        print(f"  B {decimal_interval(bound)}")
        print(f"  B(u=1/100) - B(u=0) {decimal_interval(gain)} "
              f"{'PASS (rise)' if gain > 0 else 'FAIL (fall)'}")
    print("All 220-bit slope, variance and B balls contain the 300-bit direct-covariance replay.")


if __name__ == "__main__":
    main()
