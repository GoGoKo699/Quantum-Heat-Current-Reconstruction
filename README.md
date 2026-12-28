# Quantum heat current reconstruction

**Can a single sampling interval reveal how much heat flows through a stationary quantum device?** Yes, even if a mode has made many complete turns between observations, provided the sampled modes remain distinct and the temperature and bath assignment of each transition are known. If sampled modes coincide, four levels suffice to hide a current difference.

Prepare the device repeatedly, wait the same known time and measure the system. No bath measurement is needed. For distinct energies, record final populations for each starting level. For degenerate energies, include coherence within each energy space.

## What one interval reveals

| Observation | Consequence |
|---|---|
| Distinct eigenvalues on the measured sector | A linear system recovers the restricted generator and the steady current from each bath. |
| At most three levels | The currents are determined at every positive lag, even at a collision. |
| Four levels at resonance | Two devices can have identical full quantum channels and different heat currents. The example allows adjustable diagonal dephasing. |
| Near a collision | In a bounded four-level class, the worst-case number of calls grows as the inverse square of the minimum allowed eigenvalue separation at fixed small error and confidence. |

The model is a primitive, time-independent Davies generator with known energy observable, known coherent dynamics and **one known bath per positive transition frequency**. Temperature fixes the up/down ratio. The strengths and interference between transitions of the same frequency can be unknown. The precision theorem fixes dimension, bounds the generator norm and eigenbasis condition, and restricts the lag to a compact positive interval. Exact identification has no upper limit on the lag.

### Why the thermal information matters

A measured angle cannot tell us how many full turns an oscillation made. In the [three-level example](science/reconstruction.md#a-misleading-principal-logarithm), the principal matrix logarithm fits every population measurement and gives positive rates, yet violates a known thermal ratio. For two candidates that respect the calibration, their difference $`D`$ must satisfy $`\mathrm{tr}(D^2)\gt0`$ unless they coincide. When the modes remain distinct, a change in the number of turns alone would give $`\mathrm{tr}(D^2)\le0`$. This leaves only one possible generator on the measured sector.

At a [four-level resonance](science/resonance.md), the sampled map loses the directions of the decaying modes. In one [numerical example](verification/README.md) the two hot currents are approximately **0.12776** and **0.12895** in the chosen energy and time units. The analytical construction proves equality of the sampled channels. A small change in the sampling interval separates them.

## What if a second experiment counts every energy change?

Count unmarked inelastic jumps in stationarity, keeping diagonal dephasing silent. For the two devices above, the probabilities of no clicks in one time unit are **0.074616** and **0.076485**. In fact, the [combined observations](science/counts.md) fix the current for every positive choice of strengths at this calibration. The [pair analysis](science/paired-exits.md) and [equal-exit theorem](science/equal-exits.md) extend the result to other calibrations. The [triple case](science/triple.md) describes the outstanding test.

[Quantum Counting Time Arrow](https://github.com/GoGoKo699/Quantum-Counting-Time-Arrow) shows why two adjacent windows of arbitrary widths suffice to compare the entire count records of two stationary four-state chains. The thermal problem here asks what those records imply about an energy current when the sampled channels agree.

## Read and reproduce

- [Scientific guide](science/README.md) · [Model and heat convention](science/model.md) · [Reconstruction proof](science/reconstruction.md)
- [Minimum dimension and exact collision](science/resonance.md) · [Statistical cost and adaptive lower bound](science/precision.md)
- [Learning route](learning/README.md) · [Source bridge](learning/ANCHOR_BRIDGE.md) · [30 milestones](learning/MILESTONES.md)
- [Related work](references/RELATED_WORK.md) · [Bibliography](references/references.bib) · [Reader index](llms.txt)

Run from the repository root with Python 3.

```sh
python3 -m pip install mpmath==1.3.0
python3 verification/check.py
```

The [verification guide](verification/README.md) explains the exact rational checks, 180-digit examples and sensitivity to discarded coherence. Finite examples support the analysis. They cannot determine how many experiments an arbitrary adaptive protocol requires.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
