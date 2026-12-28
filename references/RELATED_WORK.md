# Related work and proof dependencies

[Overview](../README.md) · [Scientific guide](../science/README.md) · [BibTeX](references.bib)

## Thermal structure

[Davies](https://doi.org/10.1007/BF01608389) developed weak-coupling Markovian dynamics. [Alicki and Kosloff, `3.1](https://arxiv.org/pdf/1801.08314v2#page=9) explain the frequency decomposition, thermal relation and heat currents used here. [Roga, Fannes and Życzkowski](https://arxiv.org/abs/0911.5607) characterize low-dimensional Davies maps with detailed balance. We use a sum of thermal contributions. Different frequencies can couple to different baths, so a common reversible stationary distribution is generally unavailable.

The [model](../science/model.md) assumes the frequency assignment and equilibrium rate ratios. These inputs are strong. With overlapping contacts, even an entirely known generator may admit multiple physical decompositions. [Hidden Entropy Production](https://github.com/GoGoKo699/Hidden-Entropy-Production/blob/c0cbdf77d75a39c45df47de2c24fb5b63657d8e8/science/model-and-bounds.md) studies this issue in continuously observed reciprocal harmonic networks. Here the four-level obstruction persists with known assignments, entirely from sampling.

## Recovering a generator

[Bauer, Seifert and van der Meer, `3](https://arxiv.org/abs/2412.15642) study the same stroboscopic inverse problem for Markov networks. Their results include sufficient sampling conditions for uniqueness, uniqueness for distinct real eigenvalues and bounds over competing generators. Their framework allows more general rate matrices. In our nondegenerate model the upward and downward rates on a given edge must change together. This supplies a positivity identity on **differences** that excludes competing logarithms even when complex eigenvalues have completed multiple turns.

[Baake and Sumner, Theorem 2.1](https://arxiv.org/abs/2311.02596) give the cyclic-matrix centralizer facts and analyze Markov embedding through dimension four. The simultaneous triangular description is classical. Their embedding problem does not impose a given two-temperature assignment or ask whether coincident embeddings carry different heat. The [resonance proof](../science/resonance.md) fixes that assignment, constructs a common stationary distribution and period, separates the current and matches the quantum coherences.

[Yue, Thunberg and Gonçalves](https://arxiv.org/abs/1605.06973) study structural information in system aliasing. [Cubitt, Eisert and Wolf](https://arxiv.org/abs/0908.2128) establish hardness results on general channel embeddability. [Parvaiz and colleagues](https://arxiv.org/abs/2501.05270) analyze autonomous and controlled identification, including sampled systems under spectral restrictions. [Chen and Yu](https://arxiv.org/abs/2607.28610) give experiment and evolution-time bounds for estimating generator coefficients. Here there is one prescribed lag and a thermal promise. We make no general claim about deciding embeddability or the computational cost of learning large systems.

[Quantum Detailed Balance Readout](https://github.com/GoGoKo699/Quantum-Detailed-Balance-Readout/blob/b8bf357b9ead3f5699ee1654c2dc44cf3a33b9a4/science/alias.md) builds distinct channels with identical matched-basis statistics. Our preparation and readout may differ. The collision here equates the full channels. [Lindblad Probe Complexity](https://github.com/GoGoKo699/Lindblad-Probe-Complexity/blob/cc808a18e7e309b89bd74273bab9e5221a0af4cd/science/delay.md) uses a norm cap and a short-time comparison to study preparation resources. Our exact inverse does not need a time cutoff.

## Statistical cost

The [precision proof](../science/precision.md) uses elementary resolvent perturbation estimates, bounded-variable concentration and binary data processing. Its lower bound uses the classical simulation idea of [Demkowicz-Dobrzański, Kołodyński and Guţă](https://arxiv.org/abs/1201.3940). We apply a common mixture to two full channels close to the same interior Choi matrix. The device construction supplies a fixed current difference while the channel separation vanishes. The upper bound uses a weighted linear residual and direct stationary-state estimation to avoid losing another inverse gap.

The comparison concerns the stated access and calibration assumptions. The cited works supply substantial ingredients. The contribution here is their use with a positive trace form, a minimum-dimension thermal collision and a matching measurement cost in the near-collision regime. The comparison is selective and does not establish exhaustive priority.

## Counting unmarked transitions

[Landi, Kewming, Mitchison and Potts](https://doi.org/10.1103/PRXQuantum.5.020201) supply the counting-field formalism and local detailed balance. The [stationary comparison theorem](https://github.com/GoGoKo699/Quantum-Counting-Time-Arrow/blob/e3056457e817d559459cebbc385ca5a5518d2b32/science/comparing-counters.md) gives the two-window bound, rate-class weights and scalar return test. The [thermal application](../science/counts.md) adds the one-lag channel and known assignment, tests the collision, and derives constraints on current ambiguity. Its polynomial certificate concerns the constant-exit thermal problem.
