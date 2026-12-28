# From a sampled channel to a heat current

[Repository overview](../README.md) · [Learning route](../learning/README.md) · [Numerical checks](../verification/README.md)

At stationarity a two-bath conductor holds its energy fixed. The second law tells us the allowed direction of heat flow. Its magnitude depends on the traffic between levels. An observer who records the device every few seconds may miss entire circulations. The missing turns matter only if more than one physically admissible process can explain the record.

## Reading the argument

1. [Measure the energy blocks](model.md). The known bath assignment fixes the ratio of upward to downward transfers. Prepare the device repeatedly, wait the same time and read out the system. Within degenerate levels keep the coherences.
2. [Recover the generator](reconstruction.md). The moduli of the observed eigenvalues give decay rates. A quadratic identity forces any hidden change of rotation frequencies to vanish when the sampled restriction is cyclic. This gives a linear reconstruction without a rate cutoff.
3. [Find the first obstruction](resonance.md). Three levels cannot hide a current difference in this model. Four levels suffice. The populations complete one rotation, and adjustable diagonal dephasing equalizes all remaining coherence decays.
4. [Count the experiments](precision.md). The separation between sampled eigenvalues controls an inverse problem. At fixed accuracy, bounded strength, bounded eigenbasis condition and fixed dimension, an inverse-square worst-case law holds for a class containing the perturbed four-level pair.
5. [Compare the evidence](../verification/README.md). A wrapped qutrit, a coherent doublet and a four-level collision test different steps of the argument. [Related work](../references/RELATED_WORK.md) identifies the inputs used in each step.

## Adding a separate detector

[Counting jumps](counts.md) starts with the four-level example. Follow [pairs](paired-exits.md) for the problem of assigning measured exit rates to physical levels, [equal exits](equal-exits.md) for the Poisson limit, and [a triple](triple.md) for the return-probability test. This experiment supplies extra observations beyond the one-lag precision model.

## Interpretation

The observation time can be long. What matters for exact inversion is whether the measured channel still singles out the relevant invariant directions. A complete turn can be harmless when distinct decay factors keep modes distinguishable. It becomes dangerous when the sampled channel acts as a scalar on a subspace where several different thermal generators can act.

The reconstruction condition is sufficient. Its failure alone does not diagnose ambiguity. When the measured sector has a repeated eigenvalue, the three-level proof may still settle the current. Conversely, knowing the complete sampled quantum channel cannot resolve the constructed four-level collision. Repeating that same channel any number of times also gives identical statistics.

For experimental design, measure the full equal-energy blocks and examine both separation and damping before interpreting an inferred current. Changing the lag is an additional experimental resource. The lower bound assumes it is unavailable. Uncertain bath labels, drift between repetitions, fixed known dephasing in the counterexample, or a bath retaining memory between calls require separate analysis.
