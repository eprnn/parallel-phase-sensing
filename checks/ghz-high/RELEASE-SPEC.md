# Named GHZ comparator at two fixed damping values

Sanitized release copy. The frozen original is retained in project custody. The input family, damping values and comparison thresholds are unchanged.

Use p=1/2 and p=51/100, with one exposure of every physical qubit to exp(-i theta Z/2) followed by independent zero-temperature amplitude damping. Charge every input qubit on every start. Allow arbitrary joint terminal measurement. Inputs are the balanced and unbalanced GHZ states of Kielinski, Schmidt and Hammerer, restricted to the two extreme strings 0^m and 1^m, with all integer m≥1 and arbitrary fixed excited population q in [0,1]. Allow products of those blocks.

Use the exact phase QFI after damping, including all-decay events in the extreme block and the phase-independent orthogonal strings. Optimize population analytically. Verify every size 1≤m≤15 with exact rational arithmetic and outward square-root enclosures. Bound the infinite tail m≥16 by 4m eta^m, where eta=1−p, and show monotonicity on that tail. At each loss compare with eta/p and certify a unique maximizing size if the enclosures separate it.
