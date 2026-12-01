# Named input comparisons at fixed p=1/10

Sanitized release copy. The frozen original is retained in project custody. The scope of the comparisons and their thresholds are unchanged. The executable here covers the GHZ calculation.

Use exp(-i theta Z/2) followed by independent zero-temperature amplitude damping p=1/10. Count all exposed qubits and all starts. Allow arbitrary joint terminal measurements, with no noiseless reference or intermediate measurement. The per-qubit comparison is 9. To show that a state lies below 9 requires its exact information, an applicable upper bound, or a resource obstruction. A failed lower-bound certificate alone is inconclusive.

1. For Yin, Albert and Zhou, arXiv:2408.00079v4, compare the constants and explicit channel examples in Appendix E Eqs. (123)–(127) and Theorem 8, including the imported theorems. Normalize the generator Z to Z/2 by dividing phase QFI by four. State what their bounds decide when they use unspecified factors or sufficiently small damping.
2. For the balanced and unbalanced GHZ blocks of Kielinski, Schmidt and Hammerer, DOI 10.1126/sciadv.adr1439, allow all integer block sizes m≥1 and arbitrary excited population. Products of such blocks are allowed. Compute the exact all-outcome QFI in the damped two-dimensional extreme-states block including all-silent decays and any phase-blind orthogonal sectors. Use an exact finite prefix and rigorous tail for the full size comparison with 9 without optimizing interrogation time.
3. For Koczor et al., DOI 10.1088/1367-2630/ab965e, use the finite nonsymmetric sizes specified in Eq. (19), Appendix C and the paper's examples. Check sizes, input amplitudes and generator scope without reoptimizing. Use the spectral-range ceiling when it already bounds the prescribed comparison.
