# From a heat equation to an inverse problem

[Learning route](README.md) · [Milestones](MILESTONES.md) · [Scientific guide](../science/README.md)

The starting point is Robert Alicki and Ronnie Kosloff, [*Introduction to Quantum Thermodynamics: History and Prospects*, arXiv:1801.08314v2](https://arxiv.org/abs/1801.08314v2), 31 May 2018. Read the end of `3 and the opening of `3.1, specifically equations (20)–(32). The review explains how heat is computed when the generator is given. Here the available data are probabilities measured after one interval.

## Translate the forward model

| Reading | Project notation and use |
|---|---|
| [PDF p. 8, (20)–(22)](https://arxiv.org/pdf/1801.08314v2#page=8) | Expand the two commutators in the dissipator. Their gain is the jump term and their two losses form an anticommutator. Here the full generator, including coherent motion, is L. |
| [PDF p. 9, (23)–(25)](https://arxiv.org/pdf/1801.08314v2#page=9) | A frequency component links energies separated by a fixed amount. Here a positive frequency labels a lowering jump. Temperature weights the reverse jump. |
| [PDF p. 10, (26)–(32)](https://arxiv.org/pdf/1801.08314v2#page=10) | Specialize to a constant Hamiltonian. Heat entering the system has positive sign. The current of each bath is its generator's contribution to the energy derivative. |

In the [device model](../science/model.md), the known coherent term may include an energy-preserving shift. The energy observable stays fixed. We add the assumption that one known reservoir owns each positive frequency. The review's several-bath framework does not impose this assignment in general. We also retain all operators within an energy eigenspace. Covariance alone cannot justify deleting those coherences.

## Work through one edge

Let the upper level have energy one, the lower level zero, and the downward rate be two. If the thermal ratio is one quarter, the upward rate is one half. With ground and excited probabilities 0.9 and 0.1, the instantaneous heat entering through that edge is

```math
(1/2)(0.9)-2(0.1)=0.25 .
```

This current vanishes at probabilities 0.8 and 0.2. In a larger network another bath can keep this pair away from that ratio even at stationarity. Look at the [three-level example](../science/reconstruction.md#a-misleading-principal-logarithm). The two adjacent transitions together favor an upper-to-ground probability ratio of 9/16. The direct transition favors 1/64. Both conditions cannot hold, so a circulation can remain.

## Reverse the calculation

The forward calculation used the rates. Suppose instead that the final populations for each initial level are known at a fixed lag. The columns give a matrix exponential. An eigenvalue records decay and an angle. Adding one complete turn leaves that number unchanged.

Three steps go beyond the review.

1. [Thermal differences](../science/reconstruction.md) constrain how a change to a forward rate changes its partner. This forces the trace of the square of a nonzero admissible difference to be positive.
2. [A four-level resonance](../science/resonance.md) lets different generators change their eigenvectors as well as their phase information. The common stationary state and the current can then tell different stories.
3. [The measurement bound](../science/precision.md) separates exact uniqueness from statistical stability. The same spectral separation enters the reconstruction error and the difficulty of distinguishing two nearby channels.

Return to [the numerical tests](../verification/README.md) to see which part of the argument would fail if temperature information, coherence or numerical precision were discarded.
