#!/usr/bin/env python3
"""Replay the six finite N1 lower bounds using Python-FLINT Arb.

Run with a Python environment containing python-flint:
    python finite_interval_replay.py
"""

from fractions import Fraction
from math import ceil, floor

from flint import arb, ctx


ROWS = (
    (".10", ".20", ".15", ".16", ".70", 10**6, 2_812_316, "9.146095"),
    (".10", ".10", ".08", ".05", ".70", 50_000_000, 90_913_852, "14.885193"),
    (".10", ".03", ".02", ".005", ".75", 10**11, 112_110_584_624, "23.951161"),
    (".25", ".15", ".10", ".09", ".40", 20_000_000, 63_646_986, "3.440257"),
    (".25", ".04", ".03", ".008", ".45", 50_000_000_000, 64_938_121_058, "8.815992"),
    (".45", ".03", ".02", ".004", ".08", 500_000_000_000, 970_279_504_050, "2.475927"),
)


def rational_ball(value):
    ratio = Fraction(value)
    return arb(ratio.numerator) / ratio.denominator


def evaluate(row, twist_factor):
    p_text, delta_text, epsilon_text, q_text, rate_text, n, expected_n, _ = row
    p, delta, epsilon, q, rate = map(
        rational_ball, (p_text, delta_text, epsilon_text, q_text, rate_text)
    )
    eta = 1 - p
    u = epsilon / eta.sqrt()
    xi = (
        p * ((2 * delta).cos() + (2 * epsilon).cos()) * u.sin() ** 2
        + eta.sqrt() * (2 * epsilon).sin() * (2 * u).sin()
        + (2 * epsilon).cos() * (2 * u).cos()
    )
    gamma = eta.sqrt() * (2 * delta).sin() * (2 * u).sin()
    q_plus = (delta + epsilon).sin() ** 2
    assert 0 < epsilon < delta and 4 * delta < arb.pi()
    assert q_plus < q < rational_ball(".5")
    assert 0 < rate < 1 - 2 * p and 0 < xi < 1

    truncation_root = (-n * (q - q_plus) ** 2).exp()
    log_two = arb(2).log()
    entropy = -(q * q.log() + (1 - q) * (1 - q).log()) / log_two
    k_ball = (n * entropy).ceil()
    assert k_ball.is_exact()
    k = int(k_ball.unique_fmpz())
    exact_rate = Fraction(rate_text)
    m = ceil(k / exact_rate)
    total = n + 2 * m
    assert floor(m * exact_rate) == k
    assert total == expected_n

    rate_gap = 1 - 2 * p - rate
    tau = p + rate_gap / 4
    failure = (-2 * (tau - p) ** 2 * m).exp()
    failure += (-rate_gap * m * log_two / 2).exp()
    assert 0 < failure < 1

    mu = twist_factor / arb(n).root(3) ** 2
    half_mu = mu / 2
    a = 1 - mu.cos() ** (n - 2)
    b = 4 * half_mu.sin() * half_mu.cos() ** (n - 2)
    spin_variance = arb(n) / 4 * (1 + arb(n - 1) / 4 * (a - (a * a + b * b).sqrt()))
    slope = gamma * n / 2 * half_mu.cos() ** (n - 1) - n * n * truncation_root
    variance = arb(n) / 4 * (1 - xi * xi) + xi * xi * spin_variance
    variance += rational_ball("1.5") * n * n * truncation_root
    assert slope > 0 and variance > 0
    return k, m, total, eta / p, (1 - failure) * slope**2 / variance / total


def main():
    ctx.prec = 220
    print("Finite N1 bounds at 220-bit Arb precision (doubled twist)")
    for row in ROWS:
        k, m, total, benchmark, bound = evaluate(row, twist_factor=2)
        decimal = row[-1]
        assert bound > rational_ball(decimal) > benchmark
        assert bound < rational_ball(Fraction(decimal) + Fraction(1, 10**6))
        print(f"p={row[0]} k={k} m={m} N={total} bound={bound.str(25)} >= {decimal}")

    print("Controls with the undoubled twist")
    for row, expected_position in zip(ROWS[:2], (-1, 1)):
        _, _, total, benchmark, bound = evaluate(row, twist_factor=1)
        assert expected_position * (bound - benchmark) > 0
        print(f"p={row[0]} N={total} bound={bound.str(25)}")


if __name__ == "__main__":
    main()
