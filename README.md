# Parallel phase sensing without noiseless ancillas under amplitude damping

This package contains the paper's LaTeX source, the vector figure and its generator, sanitized release copies of numerical specifications, and the verification programs and reference outputs. Extract the archive before running the commands below.

The paper and source package are paired in the [Zenodo archive](https://doi.org/10.5281/zenodo.24712729) and [GitHub release v1.0.0](https://github.com/eprnn/parallel-phase-sensing/releases/tag/v1.0.0). See RIGHTS.md for the terms covering this package.

![Single-panel comic poster titled "Alice, Bob & Friends: Parallel Phase Sensing": Peggy and Alice send parallel cyan qubit phase probes straight through an AMPLITUDE DAMPING (p < 1/2) cloud beneath a NO NOISELESS ANCILLAS! sign while Referee #2 asks where the shielded reference is, and Bob and Victor (holding a certified checkmark clipboard) point to a green monitor reading Passive-Reference QFI / Qubit Attained! answering that for any damping p < 1/2 fully exposed probes still reach the passive-reference asymptotic Fisher limit, with a Lean supplement.](comic/parallel-phase-sensing.png)

*AI-generated illustration of the result (not part of the paper) — see [GitHub release v1.0.0](https://github.com/eprnn/parallel-phase-sensing/releases/tag/v1.0.0), [Zenodo](https://doi.org/10.5281/zenodo.24712729), and the [Lean supplement](lean/README.md).*

## Lean proofs

The [Lean supplement](lean/README.md) formalizes the dual-rail erasure identity, the finite posterior-score identity and the tilted-pair threshold. It also checks arithmetic from an earlier counted-reference construction. The supplement was added after the v1.0.0 archive. Its README gives build instructions and the scope of each theorem.

## Verify the files and rebuild the paper

    sha256sum -c SHA256SUMS
    (cd source && TZ=UTC SOURCE_DATE_EPOCH=1796112000 FORCE_SOURCE_DATE=1 tectonic parallel-phase-sensing.tex)
    sha256sum source/parallel-phase-sensing.pdf

The checked build used Tectonic 0.17.0 with its default LaTeX bundle. Add -C to the Tectonic command to use an already populated local cache offline. The PDF SHA-256 for the checked build is b7ecee044178d90e495c86386715ee385e0ddc76ddc35068f4686ae1e69ea4cb. The build uses the bundled vector figure. To regenerate that figure separately, run python3 -B source/plot_counted_reference.py with Matplotlib 3.11.2 and NumPy. This overwrites source/counted-reference.pdf.

## Run the numerical checks

Run these commands from the extracted directory with Python 3.10 or later. The interval programs for the balanced, tilted and finite-size checks require python-flint 0.9.0. The matrix programs require NumPy. The checks were run with Python 3.14.10 and NumPy 2.5.5. The GHZ programs use the Python standard library. The RELEASE-SPEC.md and RELEASE-SCOPE.md files are labeled sanitized copies that preserve the scientific settings and omit internal project details. Their hashes are checked by the corresponding replays. The original frozen files and their original replay outputs remain in private custody. The numeric results are unchanged.

Check the manifest and run all nine programs offline with a single command.

    python3 -B verify.py

The individual commands below are also available.

    python3 -B checks/balanced/pair_observable_replay.py
    python3 -B checks/balanced/finite_interval_replay.py
    OPENBLAS_NUM_THREADS=1 python3 -B checks/balanced/paired_matrix_replay.py
    OPENBLAS_NUM_THREADS=1 python3 -B checks/balanced/independent_matrix.py
    python3 -B checks/tilted/tilted_interval.py
    OPENBLAS_NUM_THREADS=1 python3 -B checks/tilted/tilted_matrix.py
    python3 -B checks/finite-size/finite_size_replay.py
    python3 -B checks/ghz-low/ghz_certificate.py
    python3 -B checks/ghz-high/ghz_certificate.py

- The balanced pair observable replay certifies the N=200 bound, additional fixed damping and size cases, half-damping and excitation-mirror controls. The finite interval replay in the same directory checks the separate large-block existence example with erasure-coded memory. Their reference outputs are PAIR-OBSERVABLE-OUTPUT.txt and FINITE-INTERVAL-OUTPUT.txt.
- The paired matrix replay compares the full Kraus-output SLD information for two and three sensing qubits with the conditional-variance expression. It includes a flagged dual-rail check. Its reference output is PAIRED-MATRIX-OUTPUT.txt. The independent matrix replay reconstructs the six-qubit terminal-pair moments and compares an integer interval computation with a Dicke-basis evaluation. Compare its nine finite rows to PAIR-OBSERVABLE-OUTPUT.txt. Its built-in absolute tolerances are 1e-8 for moments and 1e-10 for the Dicke comparisons.
- The tilted interval replay encloses the fixed tilted and balanced control cases at M=1,000,000 logical pairs and evaluates the corresponding limiting expressions and crossings. TILTED-INTERVAL-OUTPUT.txt supplies the reference. The tilted matrix replay checks the 64 physical outcomes and both silent and flagged decays for the small tilted control. Its reference output is tilted_matrix_expected.txt. Compare floating-point values within 1e-8 to allow for platform-dependent last digits.
- The finite-size sweep certifies every M from 3 to 100 at p=1/10 with the prescribed twist. It gives the first passing sizes for the balanced score-moment bound and for the same bound after optimizing only the final logical Y tilt. FINITE-SIZE-OUTPUT.txt also records the simpler exclusion for M=1,2.
- The GHZ replays certify maxima for the named two-string family at p=1/10 and at p=1/2 and 51/100, with an exact prefix and analytic tail bound. Each directory has its own GHZ-OUTPUT.txt. The program in ghz-low checks the GHZ portion of the broader specification supplied there.

Every physical input qubit is charged and every outcome is included. The finite terminal-pair certificates lower-bound Fisher information for the specified measurements. The GHZ maxima concern only the named family. The limiting statements follow from the analytical proofs in the paper. These checks use no experimental data and leave the unrestricted optimum at and above half damping open in the stated channel range.
