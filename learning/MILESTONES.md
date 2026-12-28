# Thirty milestones for heat current reconstruction

[Learning route](README.md) · [Alicki and Kosloff, equations (20)–(32)](ANCHOR_BRIDGE.md) · [Full results](../science/README.md)

The first ten milestones assemble the forward experiment, from one energy change to the whole sampled map. The next twenty reverse that experiment, then test its limits with an exact collision and finite data. This allocation leaves room to understand why the four-level construction and the statistical bound need different arguments.

## Background and preliminaries

### M01 · What exactly does a bath change?

Track energy into the system for a single upward and downward jump. Fix the sign before adding currents.

Starting point · [Source bridge](ANCHOR_BRIDGE.md)

### M02 · Why can a stationary device conduct?

Add the separate bath contributions. A zero energy derivative constrains their sum while allowing circulation.

Builds on M01 · [Source bridge](ANCHOR_BRIDGE.md)

### M03 · What makes a jump trace preserving in the master equation?

Expand the gain and both loss terms, relating their traces to the flow of population.

Builds on M01 · [Model](../science/model.md)

### M04 · Which energies can a jump connect?

Read the commutator with the energy observable as an energy shift. Distinguish a frequency from a pair of levels.

Builds on M03 · [Model](../science/model.md)

### M05 · What does temperature fix?

Calculate the reverse rate from a gap and a downward rate. Compare two baths that favor incompatible populations.

Builds on M02, M04 · [Source bridge](ANCHOR_BRIDGE.md)

### M06 · Can a coherence affect heat?

Use a superposition in a degenerate space to see how interference affects the gain trace.

Builds on M04, M05 · [Examples](../verification/README.md)

### M07 · Which observables survive the energy restriction?

Show that an input commuting with energy stays in that space. Use uniqueness to locate the stationary state there.

Builds on M03, M06 · [Model](../science/model.md)

### M08 · How can one sample an entire map?

Construct a spanning family of input projectors and output tests. Distinguish repeated trials at one lag from a single observation.

Builds on M07 · [Model](../science/model.md)

### M09 · What does a complex decay mode record?

Separate the modulus of a sampled mode from its phase. Explain how two rates can differ by a whole turn.

Builds on M08 · [Reconstruction](../science/reconstruction.md)

### M10 · What information is actually missing?

Assemble the forward map from temperature ratios and unknown strengths, identify the measured sector and write the current that must be inferred.

Builds on M02, M05, M07, M08, M09 · [Model](../science/model.md)

## Narrative and innovation

### M11 · Why can an ordinary logarithm mislead?

Compare competing rate matrices in the qutrit. Check column sums, positivity and thermal ratios separately.

Builds on M10 · [Examples](../verification/README.md)

### M12 · Which changes preserve thermal calibration?

Pair a change of each downward transfer with its weighted adjoint. See why a known coherent part cancels.

Builds on M05, M06, M10 · [Reconstruction](../science/reconstruction.md)

### M13 · Where does positivity enter?

In the trace of the square, separate diagonal and return paths. Explain why a nonzero allowed change has a positive value.

Builds on M12 · [Reconstruction](../science/reconstruction.md)

### M14 · Which equations use only sampled data?

Use commutation and the determinant on each spectral subspace to form a linear system from the measured projectors and moduli.

Builds on M09, M10 · [Reconstruction](../science/reconstruction.md)

### M15 · Why is a single Jordan block enough?

Act on a cyclic vector to show why commuting matrices have a constant diagonal on that block. Translate the trace constraint into an imaginary diagonal.

Builds on M14 · [Reconstruction](../science/reconstruction.md)

### M16 · Why does this identify heat?

Combine the two signs of the trace of a square. Recover the stationary state and currents without identifying individual jump operators.

Builds on M13, M15 · [Reconstruction](../science/reconstruction.md)

### M17 · How can two different inference failures be told apart?

Compare an unknown bath decomposition with a repeated sampled eigenvalue. State which ambiguity could persist at every lag.

Builds on M11, M16 · [Model](../science/model.md)

### M18 · Why can three levels handle a collision?

Use stationarity to balance the edge fluxes of a triangle. Recover a missing scale from the determinant or explain why the currents vanish.

Builds on M14, M16, M17 · [Resonance](../science/resonance.md)

### M19 · What would a genuine counterexample require?

Separate stationary distribution, damping and rotation period. Explain which of them remain visible after a full turn.

Builds on M15, M18 · [Resonance](../science/resonance.md)

### M20 · How do six couplings control three modes?

Compress the four-level rate matrix to the sum-zero plane. Identify the symmetric part adjustable by an edge-weighted Laplacian.

Builds on M19 · [Resonance](../science/resonance.md)

### M21 · Why expand the stationary state too?

Derive the leading circulating flux after subtracting the part balanced by the stationary shift. Check conservation at each vertex.

Builds on M02, M20 · [Resonance](../science/resonance.md)

### M22 · Where can the current move?

Use the augmented determinant to find a tangent that preserves five constraints and changes the hot current. Distinguish a tangent from an exact pair.

Builds on M20, M21 · [Resonance](../science/resonance.md)

### M23 · How are the two periods made identical?

Relate the trace of the squared block to the rotation frequency. Continue two roots on opposite sides of its maximum.

Builds on M22 · [Resonance](../science/resonance.md)

### M24 · Why does even full tomography fail?

Match the coherence decay using diagonal dephasing. Derive the common channel and explain why its Choi matrix has full rank.

Now add a separate unmarked counter. Derive the no-click probability, explain the error made by counting diagonal jumps, and test whether a repeated exit identifies a physical pair. For equal exits, show why the counter alone gives only a clock rate.

Builds on M18, M23 · [Resonance](../science/resonance.md) · [Counting jumps](../science/counts.md)

### M25 · What splits under a small timing shift?

Compare the eigenvalue separation and channel difference near resonance. Translate a timing shift into a fixed-lag rate rescaling.

Builds on M24 · [Resonance](../science/resonance.md)

### M26 · What does a finite sample perturb?

Propagate data error to eigenvalues and projectors. Distinguish separation, damping and eigenbasis conditioning.

Builds on M08, M14, M25 · [Precision](../science/precision.md)

### M27 · How can a noisy fit use the thermal constraint?

Balance the two residuals and bound off-diagonal errors via the commutator. Use the positive trace identity to control all remaining directions.

Builds on M13, M26 · [Precision](../science/precision.md)

### M28 · Why does the inverse gap occur only once?

Estimate the stationary state directly from the sampled map. Combine bounded state and generator errors in the current, then count trials.

Builds on M16, M27 · [Precision](../science/precision.md)

### M29 · Why can entangled probes face the same obstacle?

Use full Choi rank to simulate the alternatives by biased coins. Contrast this with the accumulation of a coherent phase.

Builds on M24, M25, M28 · [Precision](../science/precision.md)

### M30 · What can one interval establish?

Combine the exact inverse, smallest collision and matching worst-case measurement law. Identify the assumptions needed before applying any of them to an experiment.

Builds on M16, M18, M24, M28, M29 · [Synthesis](../science/README.md)
