"""Locked tilted-pair replay with outward-rounded FLINT Arb arithmetic.

Let r be the finite polarization before the Y rotation, t = sin(tilt),
and V the aligned logical Jy variance. The rotation preserves Jy and gives
ground population (1 - r*t)/2. The damping adjoint maps the score to
eta*(Y*cos(2*theta) + X*sin(2*theta))/2. Its square pulls back to
diag(1, eta**2 + p**2)/4, including the silent double-decay probability.
Distinct-site products acquire eta**2 at theta=0 by channel independence.

Writing a = 1 + 4*eta**2*V/(M*p) and b = eta*r, the measured bound is
2*eta**2*r**2*(1-t**2)/(p*(a-b*t)). With
k = (a + sqrt(a**2-b**2))/2, the identity
a-b*t-k*(1-t**2) = k*(t-b/(2*k))**2 proves the exact tilt optimum.
As M grows, r tends to 1 and V/M tends to zero. The limiting optimal bound
is 4*(1-sqrt(1-eta**2))/p, strictly above eta/p exactly when eta > 8/17.
"""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import flint
from flint import arb, ctx


SPEC_HASH = "4ea8ed8e64a8ae66a9d6e9362b310ad6558384cfd2c91c1a79c02b8c754d21ab"
M = 1_000_000
LOSSES = (Fraction(1, 2), Fraction(51, 100), Fraction(11, 20))
TARGETS = (Fraction(1, 3), Fraction(1, 2))
DECIMALS = 18


def ball(value):
    return arb(value.numerator) / value.denominator


def direct_spin():
    half_twist = 1 / arb(M).root(3) ** 2
    c = half_twist.cos()
    vz = arb(M) / 4
    d = arb(M * (M - 1)) * (1 - (2 * half_twist).cos() ** (M - 2)) / 8
    covariance = arb(M * (M - 1)) * half_twist.sin() * c ** (M - 2) / 4
    vmin = vz + (d - (d ** 2 + 4 * covariance ** 2).sqrt()) / 2
    assert vmin > 0
    return c ** (M - 1), vmin


def primary_moments(p_value, target, spin):
    polarization, vmin = spin
    p, t = ball(p_value), ball(1 - 2 * target)
    eta = 1 - p
    ground = (1 - polarization * t) / 2
    slope = M * eta * polarization * (1 - t ** 2).sqrt()
    variance = eta ** 2 * vmin + M * (p ** 2 + 2 * p * eta * ground) / 4
    assert variance > 0
    return ground, slope, variance, slope ** 2 / (2 * M * variance)


def reference_spin():
    half_twist = (arb(M).log() * (-arb(2) / 3)).exp()
    x = half_twist.sin() ** 2
    c = 1 - x
    vz = arb(M) / 4
    d = arb(M * (M - 1)) * (1 - (1 - 2 * x) ** (M - 2)) / 8
    cov_sq = (arb(M * (M - 1)) / 4) ** 2 * x * c ** (M - 2)
    gap = (d ** 2 + 4 * cov_sq).sqrt()
    return (c ** (M - 1)).sqrt(), vz - 2 * cov_sq / (d + gap)


def reference_moments(p_value, target, spin):
    polarization, vmin = spin
    p, u0 = ball(p_value), ball(target)
    eta = 1 - p
    ground = arb(1) / 2 + polarization * ball(target - Fraction(1, 2))
    slope = 2 * M * eta * polarization * (u0 * (1 - u0)).sqrt()
    single_square = (ground + (1 - ground) * (eta ** 2 + p ** 2)) / 4
    variance = M * single_square + eta ** 2 * (vmin - arb(M) / 4)
    return ground, slope, variance, slope ** 2 / (2 * M * variance)


def decimal_endpoint(value, lower):
    scaled = value * 10 ** DECIMALS
    edge = scaled.lower().floor() if lower else scaled.upper().ceil()
    integer = edge.unique_fmpz()
    assert integer is not None
    units = int(integer)
    whole, remainder = divmod(abs(units), 10 ** DECIMALS)
    return f"{'-' if units < 0 else ''}{whole}.{remainder:0{DECIMALS}d}"


def interval(value):
    return f"[{decimal_endpoint(value, True)}, {decimal_endpoint(value, False)}]"


def surd(rational, coefficient, radicand):
    if radicand == 1:
        return str(rational + coefficient)
    operator = "-" if coefficient < 0 else "+"
    return f"{rational} {operator} {abs(coefficient)}*sqrt({radicand})"


def symbolic_limits():
    # Positive root s = factor * sqrt(radicand) of 1 - eta^2.
    endpoints = (
        (Fraction(1, 2), Fraction(1, 2), 3),
        (Fraction(1, 10), Fraction(1, 10), 19),
        (Fraction(9, 17), Fraction(15, 17), 1),
    )
    print("Exact large-M endpoints")
    for p, factor, radicand in endpoints:
        eta = 1 - p
        assert factor ** 2 * radicand == 1 - eta ** 2
        best = surd(4 / p, -4 * factor / p, radicand)
        ratio = surd(4 / eta, -4 * factor / eta, radicand)
        population = surd((1 - 1 / eta) / 2, factor / (2 * eta), radicand)
        fixed_ratio = 16 * eta / (3 * (3 - eta))
        balanced_ratio = 2 * eta
        print(f"  p={p}, best B={best}, best B/(eta/p)={ratio}, best u0={population}")
        print(f"    u0=1/3 B={fixed_ratio * eta / p}, ratio={fixed_ratio}")
        print(f"    u0=1/2 B={balanced_ratio * eta / p}, ratio={balanced_ratio}")
    crossing_eta = Fraction(8, 17)
    assert 4 * crossing_eta - 1 > 0
    assert (4 * crossing_eta - 1) ** 2 == 1 - crossing_eta ** 2
    fixed_crossing_eta = Fraction(9, 19)
    assert 16 * fixed_crossing_eta == 3 * (3 - fixed_crossing_eta)
    print(f"  Strict optimal-tilt crossing on 0<p<{1 - crossing_eta}.")
    print(f"  Strict u0=1/3 crossing on 0<p<{1 - fixed_crossing_eta}.")


def main():
    spec = Path(__file__).with_name("RELEASE-SPEC.md")
    assert sha256(spec.read_bytes()).hexdigest() == SPEC_HASH
    print(f"Sanitized release specification SHA256 {SPEC_HASH}")
    symbolic_limits()
    ctx.prec = 220
    spin = direct_spin()
    with ctx.workprec(320):
        check_spin = reference_spin()
        assert all(value.contains(check) for value, check in zip(spin, check_spin))
    print(f"M={M}; physical qubits N={2*M}; python-flint {flint.__version__}")
    print(f"Arb certificates use {ctx.prec} bits and {DECIMALS} outward decimal places.")
    print(f"  finite polarization {interval(spin[0])}")
    print(f"  squeezed variance {interval(spin[1])}")
    for p in LOSSES:
        benchmark = (1 - p) / p
        for target in TARGETS:
            moments = primary_moments(p, target, spin)
            with ctx.workprec(320):
                check = reference_moments(p, target, check_spin)
                assert all(value.contains(ref) for value, ref in zip(moments, check))
            ground, slope, variance, bound = moments
            margin = bound - ball(benchmark)
            assert margin > 0 or margin < 0
            result = "PASS" if margin > 0 else "FAIL"
            print(f"p={p}, u0={target}, eta/p={benchmark}")
            print(f"  finite ground population {interval(ground)}")
            print(f"  slope {interval(slope)}")
            print(f"  variance {interval(variance)}")
            print(f"  B {interval(bound)}")
            print(f"  B - eta/p {interval(margin)} {result}")
    print("Every 220-bit enclosure contains its 320-bit alternate evaluation.")


if __name__ == "__main__":
    main()
