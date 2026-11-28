# singular-blowup-1d

Stability of the **singular self-similar blowup profile of the 1D Hou–Luo model**: paper, Lean 4 checks and Python numerics.

Author: **Bryan Sanchez** (Independent Researcher, ORCID [0009-0000-6080-5407](https://orcid.org/0009-0000-6080-5407))

---

## Paper

**Status: Preprint. Not peer reviewed.**

**Linear Spectral Theory and Conditional Nonlinear Stability of the Singular Self-Similar Profile of the 1D Hou–Luo Model**
Bryan Sanchez, 2026. Version 1.0 (24 pages).

- PDF: [`paper/stability_spectra_singular_houluo.pdf`](paper/stability_spectra_singular_houluo.pdf)
- LaTeX source: [`paper/stability_spectra_singular_houluo.tex`](paper/stability_spectra_singular_houluo.tex)
- Text version (auto-generated, for search and reading on GitHub): [`paper/stability_spectra_singular_houluo.md`](paper/stability_spectra_singular_houluo.md)
- How to cite: see [`CITATION.cff`](CITATION.cff) (GitHub's "Cite this repository" button) and the Zenodo record linked from the repository's release page.

### What the paper proves

Chen, Huang and Li (arXiv:2604.01868) found numerically the explicit singular self-similar profile
Ω̄(X) = (X−1)^{−1/2} 1_{X>1}, Θ̄ = (π/2) 1_{X>1}, (c_l, c_ω) = (2, −1) of the 1D Hou–Luo model, and conjectured that it is asymptotically stable. In the dynamic-rescaling formulation:

1. **Linear theory.** In the edge variable z = ln(X−1), on the weighted spaces L²_σ(ℝ), 0 < σ < 1/2, the linearization is conjugated by the Mellin multiplier N(s) = cos(πs)Γ(2s+2)/π to the transport–damping operator −2∂_z − e^{−z/2}. Consequences: an explicit C₀-semigroup with norm C_*(σ)e^{−2στ}; spectrum equal to the half-plane Re λ ≤ −2σ, with no eigenvalues; uniform resolvent bounds on vertical lines; and C_*(σ) = 1 exactly when σ ≤ 1/4.
2. **Nonlinear stability in a restricted class.** This holds for perturbations of the (X−1)^{−1/2} amplitude only, under five conditions: Θ kept at its profile value (the pure-step class), the support edge pinned at X = 1, a fixed gauge c_l = −U(1), c_ω = −c_l/2, small data in H¹_{1/4} ∩ H^{5/4}_{5/8}, and one real condition a(G₀) = 0. Under these conditions there is a global solution, unique among finite-dissipation solutions, with no point-mass defect at the edge and with decay e^{−2στ} in convective weighted norms. The decay is kinematic: an exact dilation maps τ ∈ [0, ∞) to a finite time interval, and the perturbation is carried towards X → ∞ rather than damped.

**Not proved:** perturbations of Θ or of the support, smooth initial data (the full conjecture), and reconstruction in the original variables. The floating-point spectral computations in the paper are supporting evidence only.

### Formal verification (what it does and does not check)

`lean/SingularBlowup/` (Lean 4.29.0, Mathlib v4.29.0) has 3 modules (`Profile`, `ConjugationSymbol`, `PhaseWeights`) and 54 declarations, with no `sorry` and no custom axioms. Every declaration depends only on `propext`, `Classical.choice` and `Quot.sound`. The modules check scalar and complex identities and inequalities used in the proofs: the symbol identity, the semigroup law of the explicit flow, sign facts, and pointwise weight inequalities. **No theorem of the paper is formalized.**

```bash
cd lean
lake build                      # builds the 3 modules
lake env lean AxiomAudit.lean   # lists the axioms used (expected: propext, Classical.choice, Quot.sound)
```

### Numerics

Python 3 (NumPy/SciPy). `numerics/stability_edge_z.py` builds the discretized linearized operator; `numerics/stability_edge_z_spectrum.py` computes the spectra reported in the paper (about 1 minute); `numerics/edge_w3_conjugation_check.py` checks the closed-form semigroup against a real-space discretization (a few minutes). Floating point, supporting evidence only.

---

## Repository layout

```text
paper/        manuscript (.tex, .pdf, auto-generated .md)
lean/         Lean 4 checks (SingularBlowup/, 3 modules)
numerics/     Python scripts for the numerical evidence in the paper
```

## Checksums

`SHA256SUMS` lists the SHA-256 hash of every other file in this version. Check with `shasum -a 256 -c SHA256SUMS` (macOS) or `sha256sum -c SHA256SUMS` (Linux).

## License

See [`LICENSE`](LICENSE).
