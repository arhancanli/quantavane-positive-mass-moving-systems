# Positive mass of moving systems in semiclassical gravity

**Arhan Canli** (Quantavane). Preprint, version 1.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In general relativity the total mass of an isolated system is never negative if its matter obeys the dominant energy condition. This is the positive mass theorem of Richard Schoen and Shing-Tung Yau and of Edward Witten. Quantum fields do not obey this condition. An [earlier paper](https://github.com/arhancanli/quantavane-positive-mass-static-bodies) treated bodies that do not change in time. This one treats systems that change in time, with quantum fields in any state of finite energy, as long as space-time is regular in the region used.

At one single instant the energy of a quantum field, added up over space with a weight that is not constant, has no lower bound. But the total mass does not change with time, so it may be computed as an average over a short time. The paper shows that this is enough.

## What is assumed
ℓ_P is the Planck length, and L is the smallest length on which the metric varies.

- **A region of space-time.** The system is used only for a time of the order in which light crosses the length L near the system, and for a time of order r at distance r.
- **One good chart.** In this region there are coordinates in which the metric is comparable to the flat metric and in which each derivative costs at most a factor 1/L near the system and 1/r far away. Space is ℝ³, and there is no horizon in the region. Gravity may be strong. No symmetry is assumed.
- **Maximal slices**, conformal to spaces of vanishing scalar curvature that have one global harmonic chart.
- **Matter:** n free, massless, minimally coupled scalar fields in any Hadamard states of finite energy, and any classical matter that obeys the dominant energy condition, or none. The only bound on the quanta is the one that the Einstein equation and the chart imply.
- The cosmological constant is zero.
- The **existence** of the solution, of the slices and of the chart is assumed.
- The **constants are not computed**. They depend on the bounds for the metric, the chart and the slices, and not on the state.

## The results
Θ = 1 + |log μL| + |c₃| + |c₄| contains the logarithm and the two free renormalisation constants. 𝓡 is an integral of the squared deviation of the metric from the flat one, and 𝓔 is the gradient energy of the metric. Both are defined in the paper.

1. **Quantum inequality for the total energy.** The averaged total energy of a quantum field on such a background is at least −C Θ ħ 𝓡/L², for every state of finite energy. The error is quadratic in the deviation from flat space.
2. **Mass, without further conditions.** M ≥ −C n Θ ħ 𝓡/L². For a system whose size is about L this is M ≥ −C n Θ ħ/L, that is C n Θ times the energy of one quantum of wavelength L. For a system of size R_b with structure of size L it is M ≥ −C n Θ (R_b/L)³ ħ/L, the same amount for each cell of size L.
3. **Positive mass.** If there are no ripples of the metric much shorter than L, in the precise form 𝓡 ≤ Λ_𝓡 𝓔, and if C n Θ ℓ_P² Λ_𝓡 ≤ L², then M ≥ 0, and M = 0 only if the region is flat and all fields are in the vacuum.
4. **An example** that moves and in which the total energy density is negative in a cavity. The metric is chosen, and the classical matter is read off from the equation. That its mass is positive can also be seen directly.
5. **Averages over compact regions.** For a free, minimally coupled scalar field on any globally hyperbolic spacetime, averages of the energy density over a compact region are bounded below by derivatives of the averaging function along the observers, with a constant that does not depend on the state. Eduardo Hafemann, Eleni-Alexandra Kontou and Joshua Procter stated such an inequality as a conjecture in [2612.03733](https://arxiv.org/abs/2612.03733), for all of spacetime. The compact form is all that their positive energy theorem for quantum fields (their Theorem 5.4) uses. So this theorem holds without the conjecture. The theorem, its proof and its smallness condition are theirs, and the smallness condition remains.

**How large must L be?** For a system of size R_b with structure of size L, an estimate of 𝓡/𝓔 turns the condition in 3 into L ≥ C (nΘ)^¼ (ℓ_P R_b)^½. For R_b = 10 km the length (ℓ_P R_b)^½ is 4·10⁻¹⁶ m, for the Sun it is 1.1·10⁻¹³ m. Structure of the size of atoms is far above this. Nucleons in a neutron star are not covered.

## How the proof works
On a maximal slice the mass is the sum of a term for the shape of space, a term for its motion, both not negative, and the weighted energy of the matter. Only the energy of the quanta can be negative. Its time average is a positive expression on classical waves. A positive quadratic expression in quantum operators can lie below its vacuum value only through its pair part. If the metric is thought to be switched on from flat space in the past, conservation of energy gives the averaged energy as the energy of the flat past, which creates no pairs, plus a term linear in the deviation from flat space. So the pair part enters with its square, and the vacuum value is a product of two small factors. Far away the averaging time has to grow with the distance; since energy is conserved, this is allowed.

## What was known
- **Classical theorems:** Schoen and Yau, Witten.
- **Mass and harmonic functions:** **Hubert Bray**, **Demetre Kazaras**, **Marcus Khuri** and **Daniel Stern** ([1911.06754](https://arxiv.org/abs/1911.06754)). Their formula shows that space pays for itself.
- **Positive energy with averaged conditions:** **Eduardo Hafemann**, **Eleni-Alexandra Kontou** and **Joshua Procter** ([2612.03733](https://arxiv.org/abs/2612.03733)).
- **States that minimise the energy averaged over a slab of space-time:** **Heiner Olbermann** ([0704.2986](https://arxiv.org/abs/0704.2986)), **Kolja Them** and **Marcos Brum** ([1302.3174](https://arxiv.org/abs/1302.3174)).
- **Quantum energy inequalities in curved spacetime:** **Christopher Fewster** ([gr-qc/9910060](https://arxiv.org/abs/gr-qc/9910060)), Fewster and **Calvin Smith** ([gr-qc/0702056](https://arxiv.org/abs/gr-qc/0702056)), Kontou and **Ken Olum** ([1410.0665](https://arxiv.org/abs/1410.0665)), **Ko Sanders** ([2308.15218](https://arxiv.org/abs/2308.15218)). Result 5 is close to these.
- **One instant of time:** **Lawrence Ford**, **Adam Helfer** and **Thomas Roman** ([gr-qc/0208045](https://arxiv.org/abs/gr-qc/0208045)).
- **A flat past:** **Stephen Fulling**, **Francis Narcowich** and **Robert Wald** (1981).
- **Back reaction and growing solutions of the linearised equations:** **Gary Horowitz** (1980), **Éanna Flanagan** and Robert Wald ([gr-qc/9602052](https://arxiv.org/abs/gr-qc/9602052)), **Stefano Galanda**, **Paolo Meda**, **Simone Murro**, **Nicola Pinamonti** and **Gabriel Schmid** ([2604.01047](https://arxiv.org/abs/2604.01047)).
- **Quadratic Hamiltonians:** **Phan Thành Nam**, **Marcin Napiórkowski** and **Jan Philip Solovej** ([1508.07321](https://arxiv.org/abs/1508.07321)).

More references are in the paper. The search for earlier work was limited. We make no claim of priority.

## What is not shown
- No positivity if ripples much shorter than L dominate, or for structure below the length above. Then only result 2 is shown.
- Nothing about massive scalar fields, Dirac or Maxwell fields or non-minimal coupling in results 1 to 4.
- No solution for a given kind of matter, and no proof that real systems have the assumed slices and coordinates.
- Nothing about black holes or the region near a singularity.
- Nothing about stability. The linearised semiclassical equations have growing solutions.
- Nothing about the relation between energy and total momentum. M is the energy.
- No value for the constants.
- The conjecture of Hafemann, Kontou and Procter in its original form, for all of spacetime with one set of constants, is not shown.

## Programs
The proofs are by hand. The programs test formulas, not estimates. Each contains controls, which it has to reject.

- `programs/total_energy_identity.py` (numpy): the identity of Section 4 for a classical field in 1+1 dimensions, on three grids. Controls: one of the five terms with the wrong sign.
- `programs/quadratic_bound.py` (numpy): the lower bound of Section 5 for random positive forms with up to six modes.
- `programs/hollow_body.py` (standard library, exact fractions): the Einstein tensor used in the example.

Python 3.9 or newer. The slowest one takes one to two minutes.

    cd programs
    ./run_and_check.sh python3 total_energy_identity.py
    ./run_and_check.sh python3 quadratic_bound.py
    ./run_and_check.sh python3 hollow_body.py

AI tools were used for assistance in all parts of this work. The author takes responsibility for the content.

## Licence
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
