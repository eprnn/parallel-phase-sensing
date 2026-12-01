#!/usr/bin/env python3
"""Verify the archive manifest and run all nine numerical checks offline."""

import ast
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
import os
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
DECIMAL = r"(-?\d+\.\d+)"
CHECKS = (
    ("balanced", "pair_observable_replay.py", "PAIR-OBSERVABLE-OUTPUT.txt"),
    ("balanced", "finite_interval_replay.py", "FINITE-INTERVAL-OUTPUT.txt"),
    ("balanced", "paired_matrix_replay.py", "PAIRED-MATRIX-OUTPUT.txt"),
    ("balanced", "independent_matrix.py", None),
    ("tilted", "tilted_interval.py", "TILTED-INTERVAL-OUTPUT.txt"),
    ("tilted", "tilted_matrix.py", None),
    ("finite-size", "finite_size_replay.py", "FINITE-SIZE-OUTPUT.txt"),
    ("ghz-low", "ghz_certificate.py", "GHZ-OUTPUT.txt"),
    ("ghz-high", "ghz_certificate.py", "GHZ-OUTPUT.txt"),
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_manifest():
    records = (ROOT / "SHA256SUMS").read_text().splitlines()
    seen = set()
    for record in records:
        expected, name = record.split("  ", 1)
        relative = Path(name)
        require(not relative.is_absolute() and ".." not in relative.parts,
                f"Invalid manifest path {name}")
        require(name not in seen, f"Duplicate manifest path {name}")
        seen.add(name)
        path = ROOT / relative
        require(sha256(path.read_bytes()).hexdigest() == expected,
                f"Checksum mismatch: {name}")
    require(len(seen) == 36, f"Expected 36 checksummed files, found {len(seen)}")
    print(f"PASS manifest ({len(seen)} files)")


def verify_tilted_matrix(observed, directory):
    expected = (directory / "tilted_matrix_expected.txt").read_text()
    labels = records = 0
    for actual, reference in zip(observed.splitlines(), expected.splitlines(), strict=True):
        if reference.startswith(("outcome ordering", "record,probability")):
            require(actual == reference, "Tilted outcome header differs")
            continue
        if "," in reference:
            key, *ref_values = reference.split(",")
            act_key, *act_values = actual.split(",")
            records += 1
        else:
            key, ref_value = reference.rsplit(maxsplit=1)
            act_key, act_value = actual.rsplit(maxsplit=1)
            ref_values, act_values = [ref_value], [act_value]
            labels += 1
        require(act_key == key, f"Tilted outcome label differs: {key}")
        for value, reference_value in zip(act_values, ref_values, strict=True):
            require(abs(Decimal(value) - Decimal(reference_value)) < Decimal("1e-8"),
                    f"Tilted matrix value differs: {key}")
    require((labels, records) == (22, 64), "Tilted outcome coverage differs")


def verify_independent_matrix(observed, directory):
    reference = (directory / "PAIR-OBSERVABLE-OUTPUT.txt").read_text()
    arb_rows = {}
    arb_pattern = (r"n=(\d+), N=\d+, p=1/(\d+), u=(0|1/100)\n"
                   r"  slope [^\n]+\n  variance [^\n]+\n  B \[" +
                   DECIMAL + ", " + DECIMAL + r"\]")
    for n, denominator, u, lo, hi in re.findall(arb_pattern, reference):
        arb_rows[n, denominator, u != "0"] = Decimal(lo), Decimal(hi)

    expected_moments = {
        False: (2.122592564993557, 0.2275, -0.064154254280239, 0.297574474318569),
        True: (2.122592564993556, 0.2274505, -0.064154254280239, 0.297425974318568),
    }
    seen_moments, seen_rows = set(), set()
    for line in observed.splitlines():
        if line.startswith("six-qubit "):
            moment_pattern = (r"six-qubit u=(0|0.01) slope/single-square/cross/variance"
                              r" (\[[^\]]+\]) mean (\S+) any-flag mass (\S+) max error (\S+)")
            match = re.fullmatch(moment_pattern, line)
            require(match is not None, "Missing six-qubit moment fields")
            u, values, mean, any_flag, max_error = match.groups()
            thermal = u != "0"
            require(thermal not in seen_moments, "Duplicate six-qubit moment row")
            seen_moments.add(thermal)
            moment_error = max(abs(a - b) for a, b in zip(
                ast.literal_eval(values), expected_moments[thermal], strict=True))
            require(moment_error < 1e-8 and float(max_error) < 1e-8
                    and abs(float(mean)) < 1e-12 and 0 < float(any_flag) < 1,
                    "Six-qubit moments differ")
            continue
        dicke_pattern = (r"(\d+) p=1/(\d+) u=(0\.0|0\.01) \[" +
                         DECIMAL + ", " + DECIMAL + r"\] Dicke " + DECIMAL +
                         r" delta vs u=0 (?:-|\[[^\]]+\]) Dicke err (\S+)")
        match = re.fullmatch(dicke_pattern, line)
        require(match is not None, "Missing Dicke fields")
        n, denominator, u, lo, hi, dicke, max_error = match.groups()
        key = n, denominator, u != "0.0"
        require(key in arb_rows and key not in seen_rows, f"Unexpected Dicke row {key}")
        seen_rows.add(key)
        ref_lo, ref_hi = arb_rows[key]
        require(Decimal(lo) <= ref_lo <= ref_hi <= Decimal(hi),
                f"Independent interval does not enclose Arb output: {key}")
        error = max(abs(Decimal(dicke) - ref_lo), abs(Decimal(dicke) - ref_hi))
        require(max(error, Decimal(max_error)) < Decimal("1e-10"),
                f"Dicke comparison differs: {key}")
    require(seen_moments == set(expected_moments) and
            len(seen_rows) == 9 and seen_rows == set(arb_rows),
            "Independent matrix coverage differs")


def run():
    verify_manifest()
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1")
    for group, script, expected in CHECKS:
        directory = ROOT / "checks" / group
        result = subprocess.run([sys.executable, "-B", script], cwd=directory,
                                env=env, capture_output=True)
        label = f"{group}/{script}"
        require(result.returncode == 0,
                f"{label} exited {result.returncode}\n"
                f"{result.stderr.decode(errors='replace').strip()}")
        if expected:
            require(result.stdout == (directory / expected).read_bytes(),
                    f"{label} differs from {expected}")
        elif script == "independent_matrix.py":
            verify_independent_matrix(result.stdout.decode(), directory)
        else:
            verify_tilted_matrix(result.stdout.decode(), directory)
        print(f"PASS {label}")
    print("All nine numerical checks passed.")


if __name__ == "__main__":
    try:
        run()
    except (OSError, ValueError, ArithmeticError) as error:
        print(f"FAIL {error}", file=sys.stderr)
        sys.exit(1)
