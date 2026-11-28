# Hou–Luo singular profile: paper v1.0

**Linear Spectral Theory and Conditional Nonlinear Stability of the Singular Self-Similar Profile of the 1D Hou–Luo Model**
Bryan Sanchez (Independent Researcher, ORCID 0009-0000-6080-5407). 24 pages.

**Preprint. Not peer reviewed.**

This release archives version 1.0 of the paper together with the Lean 4 checks and Python numerics it refers to. Zenodo assigns the DOI.

## Contents
- `paper/stability_spectra_singular_houluo.pdf`: the paper
- `paper/stability_spectra_singular_houluo.tex`: LaTeX source
- `paper/stability_spectra_singular_houluo.md`: auto-generated text version
- `lean/`: Lean 4.29.0 / Mathlib v4.29.0 development. It has 3 modules and 54 declarations, with no `sorry`, and uses only the axioms `propext`, `Classical.choice` and `Quot.sound`. It checks scalar identities and inequalities only; no theorem of the paper is formalized.
- `numerics/`: Python numerics. These are floating-point and serve as supporting evidence only.

## Results
- **Linear theory.** On L²_σ, 0<σ<1/2, in the edge variable z=ln(X−1), the linearization at the Chen–Huang–Li profile is conjugated by N(s)=cos(πs)Γ(2s+2)/π to −2∂_z−e^{−z/2}. This gives an explicit C₀-semigroup with norm C_*(σ)e^{−2στ}, spectrum equal to the half-plane Re λ ≤ −2σ with no eigenvalues, and C_*(σ)=1 exactly when σ ≤ 1/4.
- **Nonlinear stability in a restricted class.** This holds under the following conditions: pure-step class (perturbations of the Ω-amplitude only, Θ fixed), support edge pinned, fixed gauge c_l=−U(1), c_ω=−c_l/2, small data in H¹_{1/4}∩H^{5/4}_{5/8}, and one real condition a(G₀)=0. The result is a global solution, unique among finite-dissipation solutions, with no edge δ-defect and with e^{−2στ} decay in convective weighted norms. The decay is kinematic: the perturbation is transported to X→∞.
- **Open:** perturbations of Θ or of the support, smooth data (the full Chen–Huang–Li conjecture), and reconstruction in the original variables.

## Cite
See `CITATION.cff` or the Zenodo record linked from this release.
