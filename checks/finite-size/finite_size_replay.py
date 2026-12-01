#!/usr/bin/env python3
"""Certify the minimum for the frozen finite-size moment comparison.

Run python3 -B finite_size_replay.py with python-flint 0.9.0. All
nondiagnostic real arithmetic uses 220-bit Arb interval arithmetic.
"""

from hashlib import sha256
from pathlib import Path

import flint
from flint import arb, ctx


SCOPE_SHA256 = "a57a36ccf9ecc96bcd67b0c1d2faa53b557ecfc0ec18c9af424a2123edbe094f"
DIGITS = 18


def spin_moments(pairs):
    """Return r=2<Jx>/M and v=4 min Var(Jy)/M for the printed twist."""
    half_twist = 1 / arb(pairs).root(3)**2
    cosine = half_twist.cos()
    r = cosine**(pairs - 1)
    a = 1 - (2 * half_twist).cos()**(pairs - 2)
    b = 4 * half_twist.sin() * cosine**(pairs - 2)

    # In units of M/4 the covariance is [[1+g, h], [h, 1]].
    g = (pairs - 1) * a / 2
    h = (pairs - 1) * b / 4
    larger = (2 + g + (g**2 + 4 * h**2).sqrt()) / 2
    v = (1 + g - h**2) / larger
    from_paper = 1 - (pairs - 1) * b**2 / (4 * (a + (a**2 + b**2).sqrt()))
    assert v.overlaps(from_paper) and v > 0 and 0 < r < 1
    return r, v


def certificates(pairs):
    p = arb(1) / 10
    eta = 1 - p
    r, v = spin_moments(pairs)
    d = p + eta**2 * v
    c = p * eta * r
    assert 0 < c < d

    numerator = 2 * eta**2 * r**2
    balanced = numerator / d
    radical = (d**2 - c**2).sqrt()
    best_sine = c / (d + radical)
    tilted = 2 * numerator / (d + radical)
    direct = numerator * (1 - best_sine**2) / (d - c * best_sine)
    derivative = c * best_sine**2 - 2 * d * best_sine + c
    assert 0 < best_sine < 1 and derivative.contains(0)
    assert tilted.overlaps(direct) and tilted > balanced
    return balanced, tilted, best_sine


def interval(value):
    scaled = value * 10**DIGITS
    edges = [scaled.lower().floor().unique_fmpz(), scaled.upper().ceil().unique_fmpz()]
    rendered = []
    for edge in edges:
        assert edge is not None
        sign = "-" if edge < 0 else ""
        whole, fraction = divmod(abs(int(edge)), 10**DIGITS)
        rendered.append(f"{sign}{whole}.{fraction:0{DIGITS}d}")
    return "[" + ", ".join(rendered) + "]"


def verdict(value):
    assert value < 9 or value > 9, "Enclosure fails to separate the bound from 9"
    return "PASS" if value > 9 else "BELOW"


def print_transition(label, first, rows, column):
    assert first >= 4
    assert all(rows[pairs][column] < 9 for pairs in range(3, first))
    assert rows[first][column] > 9
    print(f"{label} first passing M={first}, N={2 * first}")
    print(f"  M={first - 1} {interval(rows[first - 1][column])}")
    print(f"  M={first} {interval(rows[first][column])}")


def main():
    scope = Path(__file__).with_name("RELEASE-SCOPE.md")
    assert sha256(scope.read_bytes()).hexdigest() == SCOPE_SHA256
    ctx.prec = 220
    print(f"RELEASE-SCOPE.md SHA-256 {SCOPE_SHA256}")
    print(f"python-flint {flint.__version__}, Arb precision {ctx.prec} bits")
    print(f"Outward decimal intervals to {DIGITS} places at p=1/10")
    print("M=1,2 excluded by the noiseless generator bound F_Q/N <= N=2M < 9.")
    print("M N balanced status optimized-tilt status optimal sin(alpha)")
    rows = {}
    for pairs in range(3, 101):
        balanced, tilted, sine = rows[pairs] = certificates(pairs)
        print(f"{pairs:3d} {2 * pairs:3d} {interval(balanced)} {verdict(balanced)}"
              f" {interval(tilted)} {verdict(tilted)} {interval(sine)}")

    first_balanced = next(pairs for pairs in rows if rows[pairs][0] > 9)
    first_tilted = next(pairs for pairs in rows if rows[pairs][1] > 9)
    print_transition("Balanced", first_balanced, rows, 0)
    print_transition("Optimized tilt", first_tilted, rows, 1)
    print("Every smaller M is certified below 9 for its corresponding criterion.")


if __name__ == "__main__":
    main()
