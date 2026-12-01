# Lean proofs for parallel phase sensing

This supplement accompanies [the published manuscript](../parallel-phase-sensing.pdf). It uses Lean 4.24.0 and pins mathlib and its transitive dependencies in the Lake manifest.

## Build

With Lean’s `elan` toolchain manager installed, run the following from the repository root. The cache command downloads precompiled mathlib dependencies and can be skipped if they are already available.

```sh
cd lean
lake exe cache get Mathlib.Tactic Mathlib.Data.Real.Sqrt Mathlib.Data.Complex.Basic Mathlib.Data.Fintype.BigOperators Mathlib.Data.Nat.Choose.Basic Mathlib.Algebra.BigOperators.Field
lake build
```

The default target compiles all four modules. Each module prints the axioms of its principal declarations. On the pinned toolchain these are Lean’s standard `propext`, `Classical.choice` and `Quot.sound`.

## What the proof files establish

- [Dual-rail erasure](PhaseSensing/RailErasure.lean) proves the amplitude-damping identity in Eq. (1) of Section 2. Starting with the two single-qubit Kraus matrices, it sums all four two-qubit decay branches. For every damping probability in [0, 1] and any complex input matrix, the output is the encoded input with weight 1 − p plus an orthogonal erasure flag with weight p. The identity includes off-diagonal entries and an arbitrary spectator system. The separate common-phase rotation argument is in the manuscript.
- [Posterior score](PhaseSensing/Posterior.lean) proves Eq. (7) of Section 3 for each loss count with nonzero marginal probability. It derives the adjacent-count recurrence from the binomial coefficients, sums over the finite prior support, and retains the upper-endpoint correction. The subsequent asymptotic variance estimate is a separate argument in the manuscript.
- [Tilted-pair threshold](PhaseSensing/TiltedThreshold.lean) proves that the limiting moment lower bound displayed in Section 4 exceeds (1 − p)/p exactly when p < 9/17, for 0 < p < 1. At p = 1/2 the lower bound is 8 − 4√3 > 1. The proof starts with the displayed formula. Its derivation from a spin state and a terminal measurement is in the manuscript.
- [Counted-reference arithmetic](PhaseSensing/CountedReference.lean) checks four arithmetic results for an earlier uncompressed construction related to the resource count in Eq. (5). For example, its lower-bound expression at p = 1/10 equals 72/7 > 9. The separate finite-margin lemma takes a recovery probability of at least 0.99 and a conditional sensing bound of at least 35 as inputs. The final paper derives the stronger asymptotic value 36 at this damping probability.

An end-to-end Lean proof of Theorem 1 remains open. Its compression and recovery estimates, the quantum Fisher information bounds, and the passage to the large-probe limit rely on the written proofs and cited results. The [Python checks](../checks) independently reproduce the specified finite examples.

OpenAI GPT-6.2 Sol produced the post-publication Lean proofs for Eqs. (1) and (7) and the tilted-pair comparison. OpenAI GPT-6.2 Astra integrated the files and replayed the checks. The counted-reference module is the earlier arithmetic certificate.
