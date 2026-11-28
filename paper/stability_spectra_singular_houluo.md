# Linear Spectral Theory and Conditional Nonlinear Stability of the Singular Self-Similar Profile of the 1D Hou–Luo Model

**Bryan Sanchez** (Independent Researcher, ORCID [0009-0000-6080-5407](https://orcid.org/0009-0000-6080-5407))

> **Preprint. Not peer reviewed.** Text version generated automatically from `stability_spectra_singular_houluo.tex` for search and reading on GitHub. The PDF is the authoritative version.

## Abstract

Chen, Huang and Li found numerically a singular self-similar profile of the Hou–Luo model, $`\bar\Omega(X)=(X-1)^{-1/2}\mathbf 1_{X>1}`$, $`\bar\Theta=\frac\pi2\mathbf 1_{X>1}`$, $`(c_l,c_\omega)=(2,-1)`$, proved it is a weak steady state, and conjectured asymptotic stability. We study perturbations of $`\Omega`$ supported in $`X>1`$, with $`\Theta`$ fixed, in the gauge $`c_l=-U(1)`$, $`c_\omega=-c_l/2`$. In the edge variable $`z=\ln(X-1)`$, on $`L^2_\sigma(\mathbb R)`$ for $`0<\sigma<\frac12`$, a Gamma-function Mellin multiplier conjugates the linearization to $`-2\partial_z-e^{-z/2}`$. It therefore generates a $`C_0`$-semigroup of norm $`C_*(\sigma)e^{-2\sigma\tau}`$, with spectrum $`\{\operatorname{Re}\lambda\le-2\sigma\}`$ and no eigenvalues; $`C_*=1`$ when $`\sigma\le\frac14`$. This linear theory is gauge-dependent: if instead $`c_\omega`$ holds the edge amplitude of $`\Omega`$ fixed while that of $`\Theta`$ evolves, the resulting operator has, in the sense of distributions, $`L^2_\sigma`$ eigenfunctions for every $`\operatorname{Re}\lambda>-2\sigma`$, so no comparable statement holds. Nonlinearly we prove small-data stability only in a restricted class (pure-step perturbations, pinned support, the above gauge, $`G_0`$ small in $`H^1_{1/4}\cap H^{5/4}_{5/8}`$, and $`a(G_0)=0`$). A solution exists for all rescaled times, is unique among finite-dissipation solutions of an $`s`$-clock reformulation, has no point-mass defect at the edge for the Poisson-regularized product $`U_X\Omega`$, and decays as $`e^{-2\sigma\tau}`$ by transport to $`X\to\infty`$ rather than by damping. Perturbations of $`\Theta`$ or of the support, and smooth data (the full conjecture), remain open. Floating-point computations are supporting evidence.

**MSC 2020:** 35B44, 35B35, 35C06, 35Q35, 76B03.\
**Keywords:** 1D Hou–Luo model; singular self-similar blowup; stability of self-similar profiles; Mellin transform; linearized spectrum; dynamic rescaling.

# Introduction and main result

#### Background.

The one-dimensional Hou–Luo model
``` math
\begin{equation}
\label{eq:HL}
\omega_t+u\,\omega_x=\theta_x,\qquad \theta_t+u\,\theta_x=0,\qquad u_x=H[\omega],
\end{equation}
```
($`H`$ the Hilbert transform) is a reduction of the Luo–Hou scenario for the 3D axisymmetric Euler equations \[?, ?\]; finite-time blowup of <a href="#eq:HL" data-reference-type="eqref" data-reference="eq:HL">[eq:HL]</a> and of closely related one-dimensional models is known \[?, ?\], and asymptotically self-similar blowup with smooth profiles was established by the dynamic-rescaling method \[?, ?\], following the analogous program for the De Gregorio and generalized Constantin–Lax–Majda (CLM) models \[?, ?, ?, ?, ?, ?, ?, ?, ?\]. Recently Chen, Huang and Li \[?\] observed numerically that, for smooth data degenerate at the origin, solutions of <a href="#eq:HL" data-reference-type="eqref" data-reference="eq:HL">[eq:HL]</a> can develop a second, *singular* asymptotically self-similar blowup, and showed that in the dynamic-rescaling variables of Section <a href="#sec:setup" data-reference-type="ref" data-reference="sec:setup">2</a> the explicit pair
``` math
\begin{equation}
\label{eq:profile}
\bar\Omega(X)=(X-1)^{-1/2}\mathbf 1_{\{X>1\}},\qquad
\bar\Theta(X)=\tfrac{\pi}{2}\mathbf 1_{\{X>1\}},\qquad (c_l,c_\omega)=(2,-1),
\end{equation}
```
is a steady state in the weak sense \[?, Thm. 2.3\]. They conjectured that it is asymptotically stable for suitable smooth degenerate data \[?, Conj. 2.4\]. We know of no proof of that conjecture, and no earlier spectral or stability analysis of the profile <a href="#eq:profile" data-reference-type="eqref" data-reference="eq:profile">[eq:profile]</a>.

#### Related work.

Huang, Tong and Wang \[?\] constructed an explicit one-parameter family of singular self-similar profiles of the generalized CLM model for $`a<0`$, and for $`a=0`$ proved convergence of the outer profile to an explicit singular function in self-similar coordinates; a linear or nonlinear stability analysis of the singular profiles for $`a<0`$ is not given there. The stability results available for Hou–Luo-type models concern smooth profiles: dynamic-rescaling stability for the Hou–Luo model \[?\], stability of blowup for a 1D model of axisymmetric Euler \[?\], stable self-similar blowup for CLM-type nonlocal transport equations by modulation \[?\], and stability of steady states of the De Gregorio model \[?\]; see also \[?\] for numerical and analytic work on the generalized CLM equation. Stable (open-set, modulated) nearly self-similar blowup for Boussinesq and Euler is proved in \[?, ?, ?, ?\]; there the instability directions are removed by modulation, whereas here the codimension-one condition (H4) is imposed on the data. A Lagrangian study of the complex-time singular structure of <a href="#eq:HL" data-reference-type="eqref" data-reference="eq:HL">[eq:HL]</a> itself is given in \[?\]. The closest methodological relatives of our Mellin analysis are the Hardy–Mellin resolvent bounds and essential-spectrum computations for linearizations of CLM and generalized CLM about smooth collapse profiles \[?, ?\]. None of the stability analyses just cited treats a profile with this edge singularity.

#### Notation.

Throughout, $`v=X-1`$, $`z=\ln v`$, perturbations of the singular amplitude are written $`\Omega=(X-1)^{-1/2}(1+G(z,\tau))\mathbf 1_{\{X>1\}}`$, $`L^2_\sigma(\mathbb R)=L^2(\mathbb R,e^{-2\sigma z}dz)`$, $`\widehat G(s)=\int_{\mathbb R}e^{-sz}G(z)\,dz`$ is the Mellin transform, and $`H^k_\sigma`$ is the Sobolev space on the line $`\operatorname{Re}s=\sigma`$ with norm $`\|f\|_{H^k_\sigma}^2=\frac1{2\pi}\int_{\mathbb R}(1+\xi^2)^k|\widehat f(\sigma+i\xi)|^2\,d\xi`$. The multiplier $`N(s)=\cos(\pi s)\Gamma(2s+2)/\pi`$ and the operator $`\mathcal N_{\sigma}`$ of multiplication by $`N`$ on the line $`\operatorname{Re}s=\sigma`$ (Theorem <a href="#thm:conjugation" data-reference-type="ref" data-reference="thm:conjugation">1</a>) enter the statement. For $`g:=v^{-1/2}G`$ we write $`a(G):=-\tfrac1\pi\widehat G(\tfrac12)=H[g](1)`$, the edge trace of the Hilbert transform of the perturbation; since $`N(\tfrac12)=0`$, $`a`$ vanishes on $`\mathcal N_{1/4}\mathcal Y`$ (Lemma <a href="#lem:E_Ncodim" data-reference-type="ref" data-reference="lem:E_Ncodim">8</a>) and on $`\mathcal D(M_\sigma)`$ (Remark <a href="#rem:conj_scope" data-reference-type="ref" data-reference="rem:conj_scope">1</a>(a)).

<div id="thm:main" class="mainthm">

**Main Theorem 1** (Nonlinear stability in the pure-step class). *There are constants $`\varepsilon_0,C>0`$ such that the following holds. Let $`h_0\in\mathcal Y:=H^3_{1/4}\cap H^4_{5/8}`$ be real with $`\|h_0\|_{\mathcal Y}\le1`$ (the norm of Appendix <a href="#app:weak_edge_manifolds" data-reference-type="ref" data-reference="app:weak_edge_manifolds">9</a>, equivalent to $`\|h_0\|_{H^3_{1/4}}+\|h_0\|_{H^4_{5/8}}`$), let $`0<\varepsilon\le\varepsilon_0`$, and put $`G_0:=\mathcal N_{1/4}h_0`$. (By Lemma <a href="#lem:E_Ncodim" data-reference-type="ref" data-reference="lem:E_Ncodim">8</a>, $`G_0`$ ranges exactly over the real $`G_0\in\mathcal G:=H^1_{1/4}\cap H^{5/4}_{5/8}`$ with $`a(G_0)=0`$, and $`\|h_0\|_{\mathcal Y}`$ is equivalent to $`\|G_0\|_{\mathcal G}`$.) Consider the dynamic-rescaling system <a href="#eq:dyn" data-reference-type="eqref" data-reference="eq:dyn">[eq:dyn]</a> with initial data
``` math
\Omega_0=(X-1)^{-1/2}\bigl(1+\varepsilon G_0(\ln(X-1))\bigr)\mathbf 1_{\{X>1\}},\qquad
\Theta_0=\tfrac\pi2\mathbf 1_{\{X>1\}},
```
in the following class:*

1.  **(pinned support)* $`\Omega=\Theta=0`$ on $`\{X<1\}`$ for all $`\tau`$, and $`\Omega=(X-1)^{-1/2}(1+G(\ln(X-1),\tau))`$ on $`X>1`$ with $`G(\cdot,\tau)\to0`$ at the edge, so that the singular amplitude is $`A(\tau)\equiv1`$;*

2.  **(pure-step ansatz)* $`\Theta(\cdot,\tau)\equiv\frac\pi2\mathbf 1_{\{X>1\}}`$ for all $`\tau`$ (the $`\Theta`$-component is not perturbed);*

3.  **(gauge)* the scaling exponents are slaved to the solution by the edge-stagnation and $`\Theta`$-balance conditions $`c_l(\tau)=-U(1,\tau)=2-V_G(\tau)`$, $`c_\omega(\tau)=-\tfrac12c_l(\tau)`$, where $`V_G`$ is the edge value of $`U`$ generated by $`G`$;*

4.  **(codimension-one data condition)* $`a(G_0)=H[g_0](1)=0`$.*

*Then there is a solution $`(G,c_l,c_\omega)`$ of <a href="#eq:dyn" data-reference-type="eqref" data-reference="eq:dyn">[eq:dyn]</a> in this class, defined for all $`\tau\in[0,\infty)`$ and obtained from the autonomous finite-horizon reformulation of <a href="#eq:dyn" data-reference-type="eqref" data-reference="eq:dyn">[eq:dyn]</a> (the “$`s`$-clock” of Appendix <a href="#app:weak_edge_manifolds" data-reference-type="ref" data-reference="app:weak_edge_manifolds">9</a>); it is unique among solutions of that reformulation in the finite-dissipation class of Definition <a href="#def:E_solution" data-reference-type="ref" data-reference="def:E_solution">1</a>. It keeps $`a(G(\tau))\equiv0`$, satisfies the weak-edge balance (writing $`\Theta=B(\tau)\frac\pi2\mathbf 1_{\{X>1\}}`$ and $`\Omega\sim A(\tau)(X-1)^{-1/2}`$ at the edge, $`B=A^2=1`$ for all $`\tau`$; in other words the $`\Omega`$-equation holds in $`\mathcal D'(\mathbb R\times(0,\infty))`$ across $`X=1`$, with the Poisson-regularized product of Proposition <a href="#prop:E_balance" data-reference-type="ref" data-reference="prop:E_balance">5</a> and without a $`\delta(X-1)`$ defect), and
``` math
\|G(\cdot,\tau)\|_{L^2_\sigma}\le C\varepsilon\,e^{-2\sigma\tau}\qquad\text{for every }\sigma\in[\tfrac14,\tfrac58].
```*

</div>

#### Which restrictions are hypotheses.

(H3) is a choice of gauge and (H4) is a condition on the data; both are genuine restrictions. The support condition in (H1) and the ansatz (H2) define the class in which the solution is sought. For the constructed solution, $`a(G(\tau))\equiv0`$ is proved, not assumed, and $`G(\cdot,\tau)\to0`$ at the edge (so $`A\equiv1`$) holds because $`G(\cdot,\tau)\in\mathcal G`$; the ansatz (H2) is consistent with the $`\Theta`$-equation because $`c_l+2c_\omega=0`$ and $`U+c_lX`$ vanishes at $`X=1`$ (Lemma <a href="#lem:E_reduction" data-reference-type="ref" data-reference="lem:E_reduction">4</a>(a)); and the pair $`(\Omega,\Theta)`$ satisfies <a href="#eq:dyn" data-reference-type="eqref" data-reference="eq:dyn">[eq:dyn]</a> in $`\mathcal D'(\mathbb R\times(0,\infty))`$ with the product $`U_X\Omega`$ understood as the Poisson-regularized one, namely $`\frac12\operatorname{Im}F(\cdot+i0)^2`$ (Theorem <a href="#thm:purestep" data-reference-type="ref" data-reference="thm:purestep">2</a>(3)); the coefficient of $`\delta(X-1)`$ in a product of this type depends on the regularization, and "no defect" refers to this one, which is also the one under which the profile itself is a steady state (Section <a href="#sec:setup" data-reference-type="ref" data-reference="sec:setup">2</a>). We do not show that every solution of <a href="#eq:dyn" data-reference-type="eqref" data-reference="eq:dyn">[eq:dyn]</a> with data in this class keeps the form (H1)–(H2), and uniqueness is asserted only within the class of Definition <a href="#def:E_solution" data-reference-type="ref" data-reference="def:E_solution">1</a>.

#### Why the result is global, and what “global” means.

The $`s`$-clock removes the linear transport term exactly: in the conjugated variable $`h=\mathcal N^{-1}G`$ the linear part is pure damping, $`h_s=-uh`$ with $`u=e^{-z/2}`$, and the whole half-line $`\tau\in[0,\infty)`$ corresponds to a *finite* interval $`s\in[0,s_\infty)`$, $`s_\infty=1+O(\varepsilon)`$. On it only a small-data existence and uniqueness theorem for a quasilinear transport–nonlocal equation is needed, and the energy bound is a Gronwall estimate on $`s\in[0,2]`$ that uses no decay. The decay $`\|G(\tau)\|_{L^2_\sigma}\le C\varepsilon e^{-2\sigma\tau}`$ is then a kinematic consequence of the weight: $`\|G(\tau)\|_{L^2_\sigma}=\lambda(\tau)^\sigma\|\widetilde G(s(\tau))\|_{L^2_\sigma}`$, where $`\widetilde G`$ is the $`s`$-clock solution and the dilation factor satisfies $`\lambda(\tau)\le e^{C\varepsilon}e^{-2\tau}`$. The perturbation is not damped: it is transported towards $`X\to\infty`$, and $`\widetilde G(s_\infty)`$ is in general non-zero. In the unweighted norm $`L^2(dz)`$, which is invariant under the dilation, $`\|G(\tau)\|_{L^2(dz)}=\|\widetilde G(s(\tau))\|_{L^2(dz)}`$ whenever this is finite, so no decay is obtained there. The result is therefore a statement of asymptotic stability in the weighted norms of the Main Theorem, for perturbations of $`\Omega`$ only, in a fixed gauge without modulation, for data in the class (H1)–(H4); the constructed solution stays in this class.

#### Interpretation of the $`s`$-clock.

We expect, but do not use, that with $`c_\omega=-c_l/2`$ the time $`s`$ coincides with the physical time of <a href="#eq:HL" data-reference-type="eqref" data-reference="eq:HL">[eq:HL]</a> (up to normalization) in a frame attached to the edge, so that $`s_\infty`$ would be the blowup time and the Main Theorem a statement about <a href="#eq:HL" data-reference-type="eqref" data-reference="eq:HL">[eq:HL]</a> up to the blowup time in that frame, together with the decay of the dilated perturbation as one zooms in. We have not checked this identification against the original variables, and nothing in the paper depends on it.

#### What the Main Theorem does not say.

(i) It is not a stability theorem for <a href="#eq:HL" data-reference-type="eqref" data-reference="eq:HL">[eq:HL]</a> in a full neighbourhood of the profile: $`\Theta`$, the support $`\{X\ge 1\}`$ and the edge amplitude are not perturbed, and $`a(G_0)=0`$ is one real condition on the data. (ii) It does not cover smooth degenerate data, i.e. it does not settle Conjecture 2.4 of \[?\]; the transition from smooth data to the $`(X-1)^{-1/2}\mathbf 1_{X>1}`$ edge (“Stage 1” in \[?\]) is open. (iii) Whether the condition $`a(G_0)=0`$ can be removed by an additional modulation parameter is open. Choosing $`c_\omega`$ to keep the edge amplitude of $`\Omega`$ fixed while $`\Theta`$ evolves, instead of imposing (H3)–(H4), does not help: Remark <a href="#rem:gauge_a" data-reference-type="ref" data-reference="rem:gauge_a">2</a> shows that the associated linear operator in that gauge has eigenfunctions in $`L^2_\sigma`$ for every $`\operatorname{Re}\lambda>-2\sigma`$ and that its solutions carry an edge defect. (iv) The solution is described in the dynamic-rescaling variables; we do not reconstruct it in the original variables $`(x,t)`$ of <a href="#eq:HL" data-reference-type="eqref" data-reference="eq:HL">[eq:HL]</a>. (v) The perturbation vanishes at the singular edge: $`G(\cdot,\tau)=O(v^{5/8})`$, i.e. $`\Omega-\bar\Omega=O(v^{1/8})`$.

#### Linear theory.

For $`\sigma\in(0,\frac12)`$ let $`M_\sigma=-2\partial_z+\frac12Q_{\mathrm{op}}`$ be the linearization of <a href="#eq:dyn" data-reference-type="eqref" data-reference="eq:dyn">[eq:dyn]</a> at <a href="#eq:profile" data-reference-type="eqref" data-reference="eq:profile">[eq:profile]</a> on $`L^2_\sigma(\mathbb R)`$ in the gauge (H3), with its maximal domain (Section <a href="#sec:setup" data-reference-type="ref" data-reference="sec:setup">2</a>; on this domain the continuation of $`\widehat G`$ vanishes at $`s=\frac12`$ automatically, Remark <a href="#rem:conj_scope" data-reference-type="ref" data-reference="rem:conj_scope">1</a>). Theorem <a href="#thm:conjugation" data-reference-type="ref" data-reference="thm:conjugation">1</a> shows that $`M_\sigma=\mathcal N(-2\partial_z-e^{-z/2})\mathcal N^{-1}`$; consequently $`M_\sigma`$ generates a $`C_0`$-semigroup with $`\|S(\tau)\|=C_*(\sigma)e^{-2\sigma\tau}`$, $`\sigma(M_\sigma)=\{\operatorname{Re}\lambda\le-2\sigma\}`$, $`M_\sigma`$ has no eigenvalue, the resolvent is bounded uniformly on vertical lines (Corollary <a href="#cor:resolvent" data-reference-type="ref" data-reference="cor:resolvent">1</a>), and the range of $`\lambda-M_\sigma`$ is not dense for $`\operatorname{Re}\lambda<-2\sigma`$. Proposition <a href="#prop:energy_form" data-reference-type="ref" data-reference="prop:energy_form">1</a> shows $`C_*(\sigma)=1`$ if and only if $`\sigma\le\frac14`$. These statements concern only perturbations of $`\Omega`$ supported in $`X\ge1`$, which is the linear counterpart of (H1)–(H4). The proof of the Main Theorem uses only the symbol identity of Theorem <a href="#thm:conjugation" data-reference-type="ref" data-reference="thm:conjugation">1</a>(1) from this section, not the semigroup or the energy form (and the decay range $`\sigma\in[\frac14,\frac58]`$ extends beyond $`\sigma<\frac12`$). Stability is understood throughout as decay of the rescaled perturbation in a convective weighted norm, with the exponents $`(c_l,c_\omega)`$ determined by the gauge; it is not decay in an unweighted norm, which is only marginal because of convection.

#### Organization.

Section <a href="#sec:setup" data-reference-type="ref" data-reference="sec:setup">2</a> sets up the equations, Section <a href="#sec:linear" data-reference-type="ref" data-reference="sec:linear">3</a> states the linear results, and Section <a href="#sec:mainproof" data-reference-type="ref" data-reference="sec:mainproof">4</a> explains the structure of the proof of the Main Theorem. Section <a href="#sec:numerics" data-reference-type="ref" data-reference="sec:numerics">5</a> reports floating-point computations, which are supporting evidence only; no result depends on them. Section <a href="#sec:limitations" data-reference-type="ref" data-reference="sec:limitations">6</a> collects the limitations and describes what a Lean 4 development checks (only scalar identities and inequalities; no theorem of this paper is formalized). Appendix <a href="#app:conj" data-reference-type="ref" data-reference="app:conj">8</a> proves the linear results and Appendix <a href="#app:weak_edge_manifolds" data-reference-type="ref" data-reference="app:weak_edge_manifolds">9</a> the Main Theorem.

# Setup

#### Model and dynamic rescaling.

Following eq. (2.4) of \[?\]:
``` math
\begin{equation}
\label{eq:dyn}
\begin{aligned}
\Omega_\tau + (U+c_l X)\Omega_X &= c_\omega\Omega + \Theta_X,\\
\Theta_\tau + (U+c_l X)\Theta_X &= (c_l+2c_\omega)\Theta,\qquad
U_X=H(\Omega),\ U(0)=0.
\end{aligned}
\end{equation}
```
The singular steady state \[?, Thm. 2.3\] (with its velocity $`\bar U`$ computed analytically):
``` math
\begin{align*}
\bar\Omega(X)&=1_{X>1}(X-1)^{-1/2},&
\bar\Theta&=\tfrac\pi2\,1_{X>1},&
c_l&=2,& c_\omega&=-1,\\
\bar U(X)&=2\sqrt{1-X}-2\ (X<1),& &-2\ (X>1),&
U(1)&=-2.
\end{align*}
```
Across the support edge $`X=1`$ on $`\mathbb{R}`$, $`(\bar U(1)+c_l)\bar\Theta_X=0`$ satisfies the distributional $`\Theta`$-equation, while in the divergence form $`\Omega_\tau+\partial_X((U+c_l X)\Omega)-(U_X+c_l)\Omega=c_\omega\Omega+\Theta_X`$ of the $`\Omega`$-equation the upper-half-plane square $`(\bar\Omega+i\bar U_X)^2=(X+i0-1)^{-1}=\mathrm{p.v.}(X-1)^{-1}-i\pi\delta(X-1)`$ gives $`-[\bar U_X\bar\Omega]_{\delta(X-1)}=\tfrac{\pi}{2}\delta(X-1)`$, matching $`\bar\Theta_X=\tfrac{\pi}{2}\delta(X-1)`$.

#### Linearized operator.

Write perturbations of the vorticity on $`X>1`$ as $`\delta\Omega=g=v^{-1/2}G(z)`$ ($`v=X-1`$, $`z=\ln v`$) and keep $`\Theta=\bar\Theta`$. In the gauge (H3), $`c_l=2-V_G`$, $`c_l+2c_\omega=0`$, which removes the singular dilation drift $`\tfrac12 e^{-z}V_G`$ present at fixed $`(c_l,c_\omega)`$, the linearization of the $`\Omega`$-equation of <a href="#eq:dyn" data-reference-type="eqref" data-reference="eq:dyn">[eq:dyn]</a> at the profile is
``` math
\begin{equation}
\label{eq:ops}
M_\sigma G:=-2\partial_zG+\tfrac12 Q_{\mathrm{op}}G=-2\partial_zG+e^{-z/2}T_cG,
\end{equation}
```
where $`(Q_{\mathrm{op}}G)(v)=\frac1v\int_0^vH[g](1+y)\,dy`$ is the edge average of the perturbation of $`U_X`$ and $`T_c`$ is the Mellin–Fourier multiplier on $`L^2_\sigma(\mathbb{R})`$ with symbol $`\widehat{T_c G}(s)=c(s)\widehat{G}(s)`$ on $`\operatorname{Re}s=\sigma`$, $`c(s):=-\tan(\pi s)/(2s+1)`$. (The symbol follows from the classical identity $`\frac1\pi\operatorname{p.v.}\!\int_0^\infty t^{\beta-1}(y-t)^{-1}dt=\cot(\pi\beta)y^{\beta-1}`$, $`0<\operatorname{Re}\beta<1`$ \[?, 3.222.2\]; see the paragraph “Operators $`N_\sigma`$, $`Q`$” of Appendix <a href="#app:weak_edge_manifolds" data-reference-type="ref" data-reference="app:weak_edge_manifolds">9</a>, where $`Q=Q_{\mathrm{op}}`$.) It is the linear part of the pure-step equation <a href="#eq:E_phys" data-reference-type="eqref" data-reference="eq:E_phys">[eq:E_phys]</a>. For $`\sigma\in(0,\frac12)`$ the symbol $`c`$ is bounded on $`\operatorname{Re}s=\sigma`$, so $`T_c`$ is bounded on $`L^2_\sigma`$ and $`e^{-z/2}T_cG\in L^2_{\sigma-1/2}(\mathbb R)\subset L^2_{\mathrm{loc}}(\mathbb R)`$ for every $`G\in L^2_\sigma`$. We let $`M_\sigma`$ act in $`\mathcal D'(\mathbb R)`$ and take the maximal domain $`\mathcal{D}(M_\sigma) := \{G\in L^2_\sigma(\mathbb{R}) : M_\sigma G\in L^2_\sigma(\mathbb{R})\}`$.

#### Symmetry directions.

System <a href="#eq:dyn" data-reference-type="eqref" data-reference="eq:dyn">[eq:dyn]</a> is invariant under the dilations $`(\Omega,\Theta)(X)\mapsto{}`$ $`(\Omega(\kappa X),\kappa^{-1}\Theta(\kappa X))`$, $`\kappa>0`$ (they keep $`U(0)=0`$), and the dilates of the profile are steady states at the same $`(c_l,c_\omega)`$. The generator at the profile, $`(X\bar\Omega_X,\,X\bar\Theta_X-\bar\Theta)`$, has $`\Omega`$-component $`v^{-1/2}G_\xi`$ on $`X>1`$ with $`G_\xi=-\frac12(1+e^{-z})`$. Neither $`G_\xi`$ nor the constant direction $`G\equiv1`$ (a change of the edge amplitude) lies in $`L^2_\sigma`$ for $`\sigma\in(0,\frac12)`$, because $`e^{-2\sigma z}`$ is not integrable as $`z\to-\infty`$; such directions are excluded by the weighted spaces in which all results of this paper are stated.

# Linear theory

<div id="thm:conjugation" class="thm">

**Theorem 1** (Conjugation to damped transport and explicit $`C_0`$-semigroup on $`L^2_\sigma(\mathbb{R})`$). *Let $`\sigma\in(0,1/2)`$, $`p:=2\sigma+\tfrac32`$, and let $`M_\sigma`$ with its maximal domain be as in <a href="#eq:ops" data-reference-type="eqref" data-reference="eq:ops">[eq:ops]</a>. Put
``` math
N(s):=\frac{\cos(\pi s)\,\Gamma(2s+2)}{\pi},\qquad
H^p_\sigma:=\Bigl\{k\in L^2_\sigma(\mathbb{R}) : (1+|t|)^p\,\widehat{k}(\sigma+it)\in L^2(\mathbb{R}_t)\Bigr\},
```
and let $`\mathcal{N}`$ be the Mellin multiplier $`\widehat{\mathcal{N}k}(s)=N(s)\widehat{k}(s)`$ on $`\operatorname{Re}s=\sigma`$. Then:*

1.  ***(Symbol.)** $`N(s+\tfrac12)\,c(s+\tfrac12)=-N(s)`$. $`N`$ is analytic and zero-free on $`|\operatorname{Re}s|<\tfrac12`$, and on each compact $`[a,b]\subset(-\tfrac12,\tfrac12)`$ there are $`0<m\le M`$ with $`m(1+|t|)^{2x+3/2}\le|N(x+it)|\le M(1+|t|)^{2x+3/2}`$ for $`x\in[a,b]`$, $`t\in\mathbb{R}`$. In particular $`\mathcal{N}:H^p_\sigma\to L^2_\sigma(\mathbb{R})`$ is an isomorphism.*

2.  ***(Conjugation.)** $`M_\sigma=\mathcal{N}A\,\mathcal{N}^{-1}`$, where $`Ak:=-2\partial_z k-e^{-z/2}k`$ on $`\mathcal{D}(A):=\{k\in H^p_\sigma: Ak\in H^p_\sigma\}`$; that is, $`\mathcal{D}(M_\sigma)=\mathcal{N}\mathcal{D}(A)`$ and $`M_\sigma\mathcal{N}k=\mathcal{N}Ak`$.*

3.  ***(Semigroup.)** $`M_\sigma`$ generates the $`C_0`$-semigroup $`S(\tau)=\mathcal{N}T(\tau)\mathcal{N}^{-1}`$ on $`L^2_\sigma(\mathbb{R})`$, where
    ``` math
    (T(\tau)k)(z)=k(z-2\tau)\,\exp\!\bigl(-(1-e^{-\tau})\,e^{-(z-2\tau)/2}\bigr),
    ```
    and there is a constant $`1\le C_*(\sigma)<\infty`$ with $`\|S(\tau)\|_{L^2_\sigma\to L^2_\sigma}=C_*(\sigma)\,e^{-2\sigma\tau}`$ for every $`\tau>0`$.*

4.  ***(Resolvent and spectrum.)** For $`\operatorname{Re}\lambda>-2\sigma`$, $`\|(\lambda-M_\sigma)^{-1}\|\le C_*(\sigma)/(\operatorname{Re}\lambda+2\sigma)`$. The spectrum is the closed half-plane $`\sigma(M_\sigma)=\{\operatorname{Re}\lambda\le-2\sigma\}`$; $`M_\sigma`$ has no eigenvalue, and for $`\operatorname{Re}\lambda<-2\sigma`$ the range of $`\lambda-M_\sigma`$ is not dense.*

</div>

<div id="cor:resolvent" class="cor">

**Corollary 1** (Resolvent bound on vertical lines; no point spectrum). *Let $`\sigma\in(0,\frac12)`$ and $`\delta>0`$. Every $`\lambda`$ with $`\operatorname{Re}\lambda=-2\sigma+\delta`$ is in the resolvent set of $`M_\sigma`$, and
``` math
\sup_{\omega\in\mathbb R}\bigl\|\bigl((-2\sigma+\delta+i\omega)-M_\sigma\bigr)^{-1}\bigr\|_{L^2_\sigma\to L^2_\sigma}\le\frac{C_*(\sigma)}{\delta}.
```
The resolvent is holomorphic on $`\{\operatorname{Re}\lambda>-2\sigma\}`$, and $`\ker(\lambda-M_\sigma)=\{0\}`$ in $`\mathcal D(M_\sigma)`$ for every $`\lambda\in\mathbb C`$.*

</div>

<div class="proof">

*Proof.* By Theorem <a href="#thm:conjugation" data-reference-type="ref" data-reference="thm:conjugation">1</a>(3), $`\|S(\tau)\|\le C_*(\sigma)e^{-2\sigma\tau}`$. Hence every $`\lambda`$ with $`\operatorname{Re}\lambda>-2\sigma`$ lies in the resolvent set and $`(\lambda-M_\sigma)^{-1}=\int_0^\infty e^{-\lambda\tau}S(\tau)\,d\tau`$ \[?, Thm. II.1.10\], whose norm is at most $`C_*(\sigma)\int_0^\infty e^{-(\operatorname{Re}\lambda+2\sigma)\tau}d\tau=C_*(\sigma)/(\operatorname{Re}\lambda+2\sigma)`$; this depends on $`\lambda`$ only through $`\operatorname{Re}\lambda`$, which gives the uniform bound on the line $`\operatorname{Re}\lambda=-2\sigma+\delta`$. The resolvent of a closed operator is holomorphic on its resolvent set \[?, Sect. IV.1\]. The absence of eigenvalues is part of Theorem <a href="#thm:conjugation" data-reference-type="ref" data-reference="thm:conjugation">1</a>(4). ◻

</div>

<div id="prop:energy_form" class="prop">

**Proposition 1** (Energy form of $`M_\sigma`$: contraction exactly for $`\sigma\le\tfrac14`$). *Let $`\sigma\in(0,\tfrac12)`$ and let $`S(\tau)`$, $`C_*(\sigma)`$ be as in Theorem <a href="#thm:conjugation" data-reference-type="ref" data-reference="thm:conjugation">1</a>.*

1.  *$`\mathcal{N}C_c^\infty(\mathbb{R})`$ is a core for $`M_\sigma`$, and for $`G`$ in it ($`\widehat{G}`$ is then analytic on $`\operatorname{Re}s>-1`$)
    ``` math
    \operatorname{Re}\langle(M_\sigma+2\sigma)G,G\rangle_{L^2_\sigma}
      =\frac{1}{2\pi}\int_{\mathbb{R}}\operatorname{Re}c(\sigma+\tfrac14+it)\,\bigl|\widehat{G}(\sigma+\tfrac14+it)\bigr|^2\,dt,
    ```
    ``` math
    \operatorname{Re}c(x+it)=-\frac{(2x+1)\sin(2\pi x)+2t\sinh(2\pi t)}{\bigl(\cos(2\pi x)+\cosh(2\pi t)\bigr)\,|2(x+it)+1|^2}
      \qquad(x+it\notin\tfrac12+\mathbb{Z}).
    ```*

2.  *If $`\sigma\le\tfrac14`$, then $`\operatorname{Re}\langle M_\sigma G,G\rangle_{L^2_\sigma}\le-2\sigma\|G\|^2_{L^2_\sigma}`$ for every $`G\in\mathcal{D}(M_\sigma)`$; hence $`\|S(\tau)\|=e^{-2\sigma\tau}`$ for all $`\tau\ge0`$, i.e. $`C_*(\sigma)=1`$.*

3.  *If $`\sigma>\tfrac14`$, there is $`G\in\mathcal{D}(M_\sigma)`$ with $`\operatorname{Re}\langle(M_\sigma+2\sigma)G,G\rangle_{L^2_\sigma}>0`$; hence $`C_*(\sigma)>1`$, and $`\|S(\tau)\|\le e^{\omega\tau}`$ fails for every $`\omega\in\mathbb{R}`$ (no equivalent of a weighted energy inequality in the $`L^2_\sigma`$ norm).*

</div>

<div id="rem:conj_scope" class="remark">

**Remark 1** (Scope of Theorem <a href="#thm:conjugation" data-reference-type="ref" data-reference="thm:conjugation">1</a>). *(a) The constraint is automatic: for $`G=\mathcal{N}k\in\mathcal{D}(M_\sigma)`$, $`e^{-z/2}k=-Ak-2\partial_zk\in L^2_\sigma`$, so $`\widehat{k}`$ is analytic on $`\sigma<\operatorname{Re}s<\sigma+\tfrac12`$ and the analytic continuation of $`\widehat{G}=N\widehat{k}`$ vanishes at $`s=\tfrac12`$ (we do not claim $`G\in L^2_{1/2}`$). The zero of $`N`$ at $`s=\tfrac12`$ is also what confines the result to $`\sigma<\tfrac12`$. (b) For $`0<\sigma\le\tfrac14`$ the plain $`L^2_\sigma`$ energy inequality holds with the sharp rate $`2\sigma`$ (Proposition <a href="#prop:energy_form" data-reference-type="ref" data-reference="prop:energy_form">1</a>). For $`\sigma>\frac14`$ it is defeated by the unboundedness of $`e^{-z/2}T_c`$ on $`L^2_\sigma`$ (it maps $`L^2_\sigma`$ into $`L^2_{\sigma-1/2}`$) together with the positive window of $`\operatorname{Re}c`$ on $`\operatorname{Re}w\in(\tfrac12,\tfrac34)`$; this is why the nonlinear analysis works with the conjugated variable $`h=\mathcal N^{-1}G`$ rather than with an $`L^2_\sigma`$ energy for $`G`$. (c) Proposition <a href="#prop:energy_form" data-reference-type="ref" data-reference="prop:energy_form">1</a> gives $`C_*=1`$ for $`\sigma\le\tfrac14`$ and $`C_*>1`$ for $`\sigma>\tfrac14`$, but no value of $`C_*(\sigma)`$ for $`\sigma>\frac14`$.*

</div>

<div id="rem:gauge_a" class="remark">

**Remark 2** (The gauge with evolving $`\Theta`$-amplitude is not used). *Instead of (H3) one may choose $`c_\omega`$ so as to keep the edge amplitude $`A\equiv1`$ of $`\Omega`$ and let the amplitude $`B(\tau)`$ of $`\Theta=B\,\frac\pi2\mathbf 1_{X>1}`$ evolve (in (H1)–(H3), by contrast, $`B\equiv1`$), with $`c_l=2-V_G`$, $`c_\omega=-1+\frac12(V_G-a(G))`$ and $`\dot B/B=-a(G)`$. On $`X>1`$ the linearization at the profile is then $`G\mapsto M_\sigma G-\frac12a(G)\cdot\mathbf 1`$, which agrees with $`M_\sigma`$ only where $`a(G)=0`$. We do not use this gauge, for the following two reasons, and decay results for the corresponding reduced system are not part of this paper.*

*(i) *Smooth unstable eigenfunctions.* Let $`\operatorname{Re}\lambda>-2\sigma`$ and let $`k_\lambda\in H^p_\sigma`$ have Mellin transform $`\widehat{k_\lambda}(s)=2\pi^2\Gamma(2s+\lambda)/\sin(2\pi s)`$ on $`\operatorname{Re}s=\sigma`$ (it decays like $`e^{-3\pi|\operatorname{Im}s|}`$ up to powers). Since $`(\lambda+2s)\widehat{k_\lambda}(s)+\widehat{k_\lambda}(s+\frac12)\equiv0`$ and $`\widehat{k_\lambda}(s+\frac12)`$ has residue $`-\pi\Gamma(1+\lambda)`$ at $`s=0`$, moving the inverse Mellin contour of $`e^{-z/2}k_\lambda`$ from $`\operatorname{Re}s=\sigma-\frac12`$ to $`\operatorname{Re}s=\sigma`$ gives $`(\lambda-A)k_\lambda=\pi\Gamma(1+\lambda)\cdot\mathbf 1`$ in $`\mathcal D'(\mathbb R)`$. By <a href="#eq:conj_weak" data-reference-type="eqref" data-reference="eq:conj_weak">[eq:conj_weak]</a> and $`N(0)=1/\pi`$, $`G_\lambda:=\mathcal Nk_\lambda\in L^2_\sigma`$ satisfies $`(\lambda-M_\sigma)G_\lambda=\Gamma(1+\lambda)\cdot\mathbf 1`$, while $`\widehat{G_\lambda}(s)=\Gamma(2s+\lambda)\Gamma(2s+2)\Gamma(s)\Gamma(1-s)`$ is analytic between $`\operatorname{Re}s=\sigma`$ and $`\operatorname{Re}s=\frac12`$ and gives $`a(G_\lambda)=-\frac1\pi\widehat{G_\lambda}(\frac12)=-2\Gamma(1+\lambda)`$. Hence $`\lambda G_\lambda=M_\sigma G_\lambda-\frac12a(G_\lambda)`$: every $`\lambda`$ with $`\operatorname{Re}\lambda>-2\sigma`$, in particular every $`\lambda`$ with $`\operatorname{Re}\lambda>0`$, is an eigenvalue, with eigenfunction $`G_\lambda\in L^2_\sigma`$, of the operator $`G\mapsto M_\sigma G-\frac12a(G)\cdot\mathbf 1`$ in the sense of distributions (note that $`\mathbf 1\notin L^2_\sigma`$, so $`G_\lambda\notin\mathcal D(M_\sigma)`$). We read this as showing that a spectral stability statement of the type of Theorem <a href="#thm:conjugation" data-reference-type="ref" data-reference="thm:conjugation">1</a> is not available in that formulation; we do not claim that the profile itself is linearly unstable. Moving the contour to the right across the poles of $`\Gamma(1-s)`$ shows that $`G_\lambda`$ is $`C^\infty`$ in $`v=e^z`$ up to $`v=0`$, with asymptotic expansion $`\sum_{m\ge1}(-1)^{m+1}\Gamma(2m+\lambda)\Gamma(2m+2)\,v^m`$ whose coefficients grow factorially; these eigenfunctions are excluded only by analyticity at the edge.*

*(ii) *Edge defect.* Steps 1–3 of the proof of Proposition <a href="#prop:E_balance" data-reference-type="ref" data-reference="prop:E_balance">5</a> do not use $`a(G)=0`$ (see the note in Step 2): for $`G\in\mathcal G`$ the term $`-U_X\Omega`$ contributes $`+\frac\pi2\delta(X-1)`$ to the $`\Omega`$-equation on $`\mathbb R`$, while now $`\Theta_X=B\,\frac\pi2\delta(X-1)`$. A solution in this gauge therefore satisfies the $`\Omega`$-equation on $`\mathbb R`$ only up to the defect $`\frac\pi2(B(\tau)-1)\delta(X-1)`$, and $`B\equiv1`$ only if $`a(G(\tau))\equiv0`$.*

</div>

# Proof of the Main Theorem: structure

The Main Theorem is Theorem <a href="#thm:purestep" data-reference-type="ref" data-reference="thm:purestep">2</a> of Appendix <a href="#app:weak_edge_manifolds" data-reference-type="ref" data-reference="app:weak_edge_manifolds">9</a> together with Lemma <a href="#lem:E_Ncodim" data-reference-type="ref" data-reference="lem:E_Ncodim">8</a>. The proof is self-contained apart from standard functional analysis (Lions’ theorem for parabolic problems on a Gelfand triple and the Lions–Magenes lemma) and the Plemelj–Privalov theorem. It has six steps.

1.  *Reduction* (Lemma <a href="#lem:E_reduction" data-reference-type="ref" data-reference="lem:E_reduction">4</a>). Under (H1)–(H3), $`c_l=2-V_G`$ and the $`\Omega`$-equation on $`X>1`$ becomes the pure-step equation <a href="#eq:E_phys" data-reference-type="eqref" data-reference="eq:E_phys">[eq:E_phys]</a>. The exact dilation covariance $`Q[F(\lambda\,\cdot)]=\sqrt\lambda\,(QF)(\lambda\,\cdot)`$ and the time change $`ds=\sqrt\lambda\,d\tau`$, $`\lambda'/\lambda=-c_l`$, turn <a href="#eq:E_phys" data-reference-type="eqref" data-reference="eq:E_phys">[eq:E_phys]</a> into the autonomous equation <a href="#eq:E_sclock" data-reference-type="eqref" data-reference="eq:E_sclock">[eq:E_sclock]</a>, which has no linear transport term; a scalar ODE for $`r=\sqrt\lambda`$ reconstructs $`\tau`$.

2.  *Conjugation and rank-one correction* (Lemmas <a href="#lem:E_Ncodim" data-reference-type="ref" data-reference="lem:E_Ncodim">8</a>–<a href="#lem:E_volterra" data-reference-type="ref" data-reference="lem:E_volterra">12</a>). With $`G=\mathcal Nh`$, the symbol identity of Theorem <a href="#thm:conjugation" data-reference-type="ref" data-reference="thm:conjugation">1</a>(1) turns <a href="#eq:E_sclock" data-reference-type="eqref" data-reference="eq:E_sclock">[eq:E_sclock]</a> into $`h_s+uh=\mathcal N^{-1}\mathcal P(\mathcal Nh)`$. Because $`N(\frac12)=0`$, $`\mathcal N^{-1}`$ of the nonlinearity depends on the line on which it is evaluated; the difference is a rank-one term proportional to $`a(\mathcal P)`$, which is removed by an explicit correction $`h_{\rm rk}`$ driven by a scalar Volterra equation.

3.  *Energy estimate* (Lemmas <a href="#lem:E_diss" data-reference-type="ref" data-reference="lem:E_diss">13</a>, <a href="#lem:E_TC" data-reference-type="ref" data-reference="lem:E_TC">14</a>, Proposition <a href="#prop:E_apriori" data-reference-type="ref" data-reference="prop:E_apriori">2</a>). In hierarchical Sobolev norms the damping $`u`$ gives an exact dissipation, and the conjugated transport term is bounded after symmetrization because the phase of $`N`$ cancels exactly; this gives $`E'\le C\varepsilon E+C\varepsilon^3`$ on $`s\in[0,2]`$.

4.  *Existence and uniqueness* (Propositions <a href="#prop:E_viscous" data-reference-type="ref" data-reference="prop:E_viscous">3</a>, <a href="#prop:E_lower" data-reference-type="ref" data-reference="prop:E_lower">4</a>). A viscous regularization, a lower-norm estimate and the vanishing-viscosity limit give a unique solution in the finite-dissipation class (Theorem <a href="#thm:purestep" data-reference-type="ref" data-reference="thm:purestep">2</a>(1)).

5.  *Horizon* (Lemma <a href="#lem:E_V" data-reference-type="ref" data-reference="lem:E_V">15</a>). The ODE for $`r`$ reaches $`0`$ at $`s_\infty=1+O(\varepsilon)`$, the inverse time change covers $`\tau\in[0,\infty)`$, and the weighted decay follows from the dilation identity (Theorem <a href="#thm:purestep" data-reference-type="ref" data-reference="thm:purestep">2</a>(2)).

6.  *No edge defect* (Proposition <a href="#prop:E_balance" data-reference-type="ref" data-reference="prop:E_balance">5</a>). The $`\delta(X-1)`$-coefficient of the Poisson-regularized product $`U_X\Omega`$ is exactly $`-\frac\pi2`$, which cancels $`\Theta_X=\frac\pi2\delta(X-1)`$ (Theorem <a href="#thm:purestep" data-reference-type="ref" data-reference="thm:purestep">2</a>(3)).

No analyticity of the data is used or propagated.

<div class="proof">

*Proof of the Main Theorem.* Take $`\varepsilon_0`$ and $`C`$ as in Theorem <a href="#thm:purestep" data-reference-type="ref" data-reference="thm:purestep">2</a>. Part (1) of that theorem gives the $`s`$-clock solution and its uniqueness in the class of Definition <a href="#def:E_solution" data-reference-type="ref" data-reference="def:E_solution">1</a>; part (2) gives the solution for all $`\tau\in[0,\infty)`$, the exponents $`c_l=2-V_G`$, $`c_\omega=-c_l/2`$ required by (H3), $`a(G(\cdot,\tau))\equiv0`$ and the decay; part (3) gives the $`\Omega`$-equation in $`\mathcal D'(\mathbb R\times(0,\infty))`$ without a $`\delta(X-1)`$ defect. The pair $`(\Omega,\Theta)`$ has the form (H1)–(H2) by construction, the $`\Theta`$-equation holds in $`\mathcal D'`$ by Lemma <a href="#lem:E_reduction" data-reference-type="ref" data-reference="lem:E_reduction">4</a>(a), and $`A\equiv1`$ because $`G(\cdot,\tau)\in\mathcal G`$ satisfies $`|G|\le Cv^{5/8}`$ near $`v=0`$ ($`e^{-5z/8}G\in H^{5/4}\subset L^\infty`$). The description of the data is Lemma <a href="#lem:E_Ncodim" data-reference-type="ref" data-reference="lem:E_Ncodim">8</a>. ◻

</div>

# Numerical evidence

The computations in this section are floating-point (double precision, no interval arithmetic). They test no theorem of this paper, no result depends on them, and they are reported only as supporting evidence. The scripts are in the directory `numerics/` of the repository (Section <a href="#sec:availability" data-reference-type="ref" data-reference="sec:availability">7</a>): `stability_edge_z_spectrum.py` for item (1) and `edge_w3_conjugation_check.py` for item (2).

#### Discretization and edge condition.

The operator $`M_\sigma`$ of <a href="#eq:ops" data-reference-type="eqref" data-reference="eq:ops">[eq:ops]</a> is discretized on a truncated interval $`z\in[z_{\min},z_{\max}]`$, on an equispaced $`z`$-grid (edge-resolved). The left end is an inflow boundary for $`-2\partial_z`$, and we impose $`G(z_{\min})=0`$. Without this condition, and with the edge average $`Q_{\mathrm{op}}G`$ truncated at $`z_{\min}`$, the matrix has a spurious real eigenvalue with $`\operatorname{Re}\lambda\approx+1.4`$ to $`+1.7`$; with the tail of the edge average included and a consistent Hilbert quadrature, the free-edge matrix instead has an edge-node mode whose growth rate increases with the number $`N`$ of grid points. Free-edge spectra are properties of the discretization, and we draw no conclusion from them.

#### Observations.

(1) *Spectra.* On the edge-resolved grid, over a five-grid sweep with $`N\in[1200,2200]`$, $`z_{\min}\in\{-14,-16\}`$, $`z_{\max}\in\{7,10\}`$, no eigenvalue has $`\operatorname{Re}\lambda>0`$ and $`\max\operatorname{Re}\lambda\in[-0.0014,-0.0006]`$; the discretization is unweighted, i.e. it corresponds to $`\sigma=0`$, so the rightmost eigenvalues near $`-10^{-3}`$ reflect the marginal transport continuum on the imaginary axis and say nothing about the half-plane spectrum $`\{\operatorname{Re}\lambda\le-2\sigma\}`$ of Theorem <a href="#thm:conjugation" data-reference-type="ref" data-reference="thm:conjugation">1</a>. Grid functions vanish near $`v=0`$, so the edge eigenfunctions $`G_\lambda`$ of Remark <a href="#rem:gauge_a" data-reference-type="ref" data-reference="rem:gauge_a">2</a> are invisible to them. (2) *Closed-form semigroup.* For $`k_0=u^ae^{-bu}`$ ($`u=e^{-z/2}`$, $`a>0`$, $`\operatorname{Re}b>0`$) one has $`\widehat{k_0}(s)=2\Gamma(2s+a)b^{-2s-a}`$ and $`T(\tau)k_0=e^{a\tau}u^a\exp(-(b+1-e^{-\tau})e^{\tau}u)`$, so $`\widehat{S(\tau)\mathcal Nk_0}(s)=N(s)e^{-2s\tau}\,2\Gamma(2s+a)(b+1-e^{-\tau})^{-2s-a}`$. A real-space discretization of $`\exp(\tau M_\sigma)`$ applied to such data agrees with this formula, in maximum absolute error on $`z\in(-8,5)`$ (data of size $`\max|G_0|\approx0.2`$; $`a=b=1`$, $`\sigma=0.3`$, $`\tau\in\{\frac14,\frac12,1\}`$), to $`4.8\cdot10^{-4}`$ for $`N=1500`$ and $`2.4\cdot10^{-4}`$ for $`N=3000`$.

# Scope, limitations and Lean checks

#### Scope.

- The Main Theorem (Theorem <a href="#thm:purestep" data-reference-type="ref" data-reference="thm:purestep">2</a>) concerns perturbations of $`\Omega`$ only, in the pure-step class with pinned support and amplitude, in the fixed gauge (H3) without modulation, and for data satisfying the codimension-one condition $`a(G_0)=0`$. Whether (H4) can be removed by an additional modulation parameter is open.

- Stability is asymptotic stability in the weighted norms of the Main Theorem: the decay is the dilation identity of Section <a href="#sec:intro" data-reference-type="ref" data-reference="sec:intro">1</a>, and the perturbation is transported towards $`X\to\infty`$.

- Uniqueness is asserted in the class of finite-dissipation solutions of Definition <a href="#def:E_solution" data-reference-type="ref" data-reference="def:E_solution">1</a>; uniqueness among all distributional solutions of <a href="#eq:dyn" data-reference-type="eqref" data-reference="eq:dyn">[eq:dyn]</a>, and the propagation of analyticity of the data, are not claimed. Solutions with a $`\sqrt v`$ cusp in $`\Theta`$ are not treated.

- How smooth degenerate data on $`\mathbb R`$ form the singular edge (Stage 1 of \[?\]), perturbations of $`\Theta`$ and of the support, the reconstruction in the original variables of <a href="#eq:HL" data-reference-type="eqref" data-reference="eq:HL">[eq:HL]</a>, the 2D Boussinesq analogue, and the generalized CLM family are not treated.

#### Machine-checked scalar identities.

The repository (Section <a href="#sec:availability" data-reference-type="ref" data-reference="sec:availability">7</a>) contains a Lean 4 development (directory `lean/SingularBlowup`; Lean v4.29.0, Mathlib v4.29.0, with the exact revision pinned in `lake-manifest.json`) of three modules with 54 declarations. It contains no `sorry` and no custom axioms, and all declarations depend only on the standard axioms `propext`, `Classical.choice` and `Quot.sound` (checked by `lake env lean AxiomAudit.lean` in `lean/`). No theorem of this paper is formalized: Gamma functions as analytic objects, singular integrals, weighted Sobolev spaces, semigroups and the PDE estimates are not formalized. The modules check only the following scalar identities and inequalities. Module `ConjugationSymbol`: the symbol identity $`N(s+\frac12)c(s+\frac12)=-N(s)`$ and $`N(\frac12)=0`$ as identities of explicit complex functions; the semigroup law, the characteristic ODE and the pointwise bound $`|T(\tau)k(z)|\le|k(z-2\tau)|`$ for the explicit flow $`T(\tau)`$; the sign of $`c`$ on $`(0,\frac12)`$ and on $`(\frac12,1)`$; and, for $`0<x<\frac12`$, the positivity of the numerator and of the factor $`\cos(2\pi x)+\cosh(2\pi t)`$ in the formula for $`\operatorname{Re}c(x+it)`$ (not the formula itself). These enter Theorem <a href="#thm:conjugation" data-reference-type="ref" data-reference="thm:conjugation">1</a> and Proposition <a href="#prop:energy_form" data-reference-type="ref" data-reference="prop:energy_form">1</a>. Module `Profile`: the elementary steady-state identities of the profile on $`X>1`$ and at the edge ($`\bar U(1)+c_l=0`$, where the value $`\bar U(1)=-2`$ is part of the definition of $`\bar U`$ and not derived from the Hilbert transform; $`c_l+2c_\omega=0`$), and a chain-rule identity for the change of variables absorbing $`c_\omega`$. Module `PhaseWeights`: the pointwise identity for complex numbers behind the phase cancellation in Lemma <a href="#lem:E_TC" data-reference-type="ref" data-reference="lem:E_TC">14</a>, and pointwise sum-of-squares inequalities for the hierarchical weights $`c^{(3)},c^{(4)}`$ of Lemma <a href="#lem:E_diss" data-reference-type="ref" data-reference="lem:E_diss">13</a> (with constant $`\frac12`$; the integrated identities of that lemma, which give $`\frac23`$, are not formalized).

# Availability, use of AI tools, and funding

#### Code.

The Python scripts for the computations of Section <a href="#sec:numerics" data-reference-type="ref" data-reference="sec:numerics">5</a> (directory `numerics/`) and the Lean 4 sources described in Section <a href="#sec:limitations" data-reference-type="ref" data-reference="sec:limitations">6</a> (directory `lean/`) are publicly available at <https://github.com/Brsanch/singular-blowup-1d>. No experimental or observational data were used.

#### Use of AI tools.

Generative AI tools assisted with literature search, drafting and editing of the text, the numerical scripts, the Lean files, and review of drafts. The author checked all statements and proofs and is responsible for the content; no AI tool is an author.

#### Funding and competing interests.

No funding was received for this work. The author has no competing interests.

# References

1.  B. Chen, D. Huang, X. Li, *Novel self-similar finite-time blowups with singular profiles of the 1D Hou–Luo model and the 2D Boussinesq equations: a numerical investigation*, arXiv:2604.01868, 2026.

2.  D. Huang, J. Tong, X. Wang, *Self-similar finite-time blowups with singular profiles of the generalized Constantin–Lax–Majda model: theoretical and numerical investigations*, Nonlinearity **39** (2026), no. 9, 095005; arXiv:2603.25104.

3.  J. Chen, *Asymptotically self-similar blowup for 3D incompressible Euler with $`C^{1,1/3-}`$ velocity I: $`C^\infty`$ 1D limiting profiles*, arXiv:2605.15149, 2026.

4.  J. Chen, *Asymptotically self-similar blowup for 3D incompressible Euler with $`C^{1,1/3-}`$ velocity II: 3D profiles, blowup, and limiting behavior*, arXiv:2605.15130, 2026.

5.  J. Chen, T. Y. Hou, D. Huang, *Asymptotically self-similar blowup of the Hou–Luo model for the 3D Euler equations*, Ann. PDE **8** (2022), no. 2, Paper No. 24.

6.  D. Huang, X. Qin, X. Wang, D. Wei, *Exact self-similar finite-time blowup of the Hou–Luo model with smooth profiles*, Comm. Math. Phys. **406** (2025), no. 10, Paper No. 243.

7.  D. Huang, X. Qin, X. Wang, D. Wei, *Self-similar finite-time blowups with smooth profiles of the generalized Constantin–Lax–Majda model*, Arch. Ration. Mech. Anal. **248** (2024), no. 2, Paper No. 22.

8.  G. Luo, T. Y. Hou, *Potentially singular solutions of the 3D axisymmetric Euler equations*, Proc. Natl. Acad. Sci. USA **111** (2014), no. 36, 12968–12973.

9.  G. Luo, T. Y. Hou, *Toward the finite-time blowup of the 3D axisymmetric Euler equations: a numerical investigation*, Multiscale Model. Simul. **12** (2014), no. 4, 1722–1776.

10. K. Choi, A. Kiselev, Y. Yao, *Finite time blow up for a 1D model of 2D Boussinesq system*, Comm. Math. Phys. **334** (2015), no. 3, 1667–1679.

11. K. Choi, T. Y. Hou, A. Kiselev, G. Luo, V. Šverák, Y. Yao, *On the finite-time blowup of a one-dimensional model for the three-dimensional axisymmetric Euler equations*, Comm. Pure Appl. Math. **70** (2017), no. 11, 2218–2243.

12. T. Do, A. Kiselev, X. Xu, *Stability of blowup for a 1D model of axisymmetric 3D Euler equation*, J. Nonlinear Sci. **28** (2018), no. 6, 2127–2152.

13. T. M. Elgindi, T.-E. Ghoul, N. Masmoudi, *Stable self-similar blow-up for a family of nonlocal transport equations*, Anal. PDE **14** (2021), no. 3, 891–908.

14. J. Chen, T. Y. Hou, D. Huang, *On the finite time blowup of the De Gregorio model for the 3D Euler equations*, Comm. Pure Appl. Math. **74** (2021), no. 6, 1282–1350.

15. J. Chen, T. Y. Hou, *Stable nearly self-similar blowup of the 2D Boussinesq and 3D Euler equations with smooth data I: Analysis*, arXiv:2210.07191, 2022.

16. J. Chen, T. Y. Hou, *Stable nearly self-similar blowup of the 2D Boussinesq and 3D Euler equations with smooth data II: Rigorous numerics*, Multiscale Model. Simul. **23** (2025), no. 1, 25–130; arXiv:2305.05660.

17. A. Córdoba, D. Córdoba, M. A. Fontelos, *Formation of singularities for a transport equation with nonlocal velocity*, Ann. of Math. (2) **162** (2005), no. 3, 1377–1389.

18. H. Jia, S. Stewart, V. Šverák, *On the De Gregorio modification of the Constantin–Lax–Majda model*, Arch. Ration. Mech. Anal. **231** (2019), no. 2, 1269–1304.

19. T. M. Elgindi, I.-J. Jeong, *On the effects of advection and vortex stretching*, Arch. Ration. Mech. Anal. **235** (2020), no. 3, 1763–1817.

20. Z. Lei, J. Liu, X. Ren, *On the Constantin–Lax–Majda model with convection*, Comm. Math. Phys. **375** (2020), no. 1, 765–783.

21. P. Constantin, P. D. Lax, A. Majda, *A simple one-dimensional model for the three-dimensional vorticity equation*, Comm. Pure Appl. Math. **38** (1985), no. 6, 715–724.

22. S. De Gregorio, *On a one-dimensional model for the three-dimensional vorticity equation*, J. Statist. Phys. **59** (1990), no. 5–6, 1251–1263.

23. H. Okamoto, T. Sakajo, M. Wunsch, *On a generalization of the Constantin–Lax–Majda equation*, Nonlinearity **21** (2008), no. 10, 2447–2461.

24. P. M. Lushnikov, D. A. Silantyev, M. Siegel, *Collapse versus blow-up and global existence in the generalized Constantin–Lax–Majda equation*, J. Nonlinear Sci. **31** (2021), no. 5, Paper No. 82.

25. C. Rampf, S. S. V. Kolluru, *Complex-time singular structure of the 1D Hou–Luo model*, arXiv:2601.02464, 2026.

26. J. Xu, *The spectral picture of self-similar collapse in the Constantin–Lax–Majda equation*, arXiv:2607.19762, 2026.

27. J. Xu, *Edmunds–Evans essential spectra of the generalized Constantin–Lax–Majda linearization*, arXiv:2609.13220, 2026.

28. K.-J. Engel, R. Nagel, *One-Parameter Semigroups for Linear Evolution Equations*, Graduate Texts in Mathematics, vol. 194, Springer-Verlag, New York, 2000.

29. F. W. J. Olver, D. W. Lozier, R. F. Boisvert, C. W. Clark (eds.), *NIST Handbook of Mathematical Functions*, Cambridge University Press, Cambridge, 2010 (online version: <https://dlmf.nist.gov>).

30. J. Bergh, J. Löfström, *Interpolation Spaces: An Introduction*, Grundlehren der mathematischen Wissenschaften, vol. 223, Springer-Verlag, Berlin, 1976.

31. I. S. Gradshteyn, I. M. Ryzhik, *Table of Integrals, Series, and Products*, 7th ed., Academic Press, 2007.

32. N. I. Muskhelishvili, *Singular Integral Equations*, P. Noordhoff, Groningen, 1953.

33. R. Temam, *Navier–Stokes Equations: Theory and Numerical Analysis*, North-Holland, Amsterdam, 1977.

34. J.-L. Lions, E. Magenes, *Non-Homogeneous Boundary Value Problems and Applications, Vol. I*, Springer-Verlag, Berlin, 1972.

35. R. Dautray, J.-L. Lions, *Mathematical Analysis and Numerical Methods for Science and Technology, Vol. 5: Evolution Problems I*, Springer-Verlag, Berlin, 1992.

# Proof of Theorem <a href="#thm:conjugation" data-reference-type="ref" data-reference="thm:conjugation">1</a> (Conjugation to Damped Transport)

Throughout, $`\sigma\in(0,\tfrac12)`$, $`p=2\sigma+\tfrac32\in(\tfrac32,\tfrac52)`$, $`u(z):=e^{-z/2}`$, $`\widehat{f}(s)=\int_{\mathbb{R}}e^{-sz}f(z)\,dz`$, and $`\Sigma:=\{s:\sigma-\tfrac12\le\operatorname{Re}s\le\sigma\}`$, a closed strip contained in $`|\operatorname{Re}s|<\tfrac12`$. For $`f\in L^2_a(\mathbb{R})`$ and $`\varphi`$ with $`e^{az}\varphi\in L^2`$, Parseval reads
``` math
\begin{equation}
\label{eq:conj_parseval}
\langle f,\varphi\rangle:=\int_{\mathbb{R}}f\varphi\,dz=\frac{1}{2\pi}\int_{\mathbb{R}}\widehat{f}(a+it)\,\psi(a+it)\,dt,
\qquad \psi(s):=\int_{\mathbb{R}}e^{sz}\varphi(z)\,dz .
\end{equation}
```
Fix an open strip $`\Sigma'\supset\Sigma`$ with closure in $`|\operatorname{Re}s|<\tfrac12`$. Let $`\mathcal{S}_\Sigma`$ be the class of $`\varphi(z)=\frac{1}{2\pi i}\int_{\operatorname{Re}s=a}e^{-sz}\psi(s)\,ds`$ with $`\psi`$ analytic on $`\Sigma'`$ and $`\sup_{s\in\Sigma'}|s|^j|\psi(s)|<\infty`$ for every $`j`$ (the integral does not depend on $`a\in\Sigma'\cap\mathbb{R}`$, and $`\psi(s)=\int e^{sz}\varphi\,dz`$ there). Then $`C_c^\infty(\mathbb{R})\subset\mathcal{S}_\Sigma`$, and every $`\varphi\in\mathcal{S}_\Sigma`$ is smooth with $`e^{az}\varphi^{(j)}\in L^2`$ for all $`j`$ and all $`a\in[\sigma-\tfrac12,\sigma]`$.

<div id="lem:conj_symbol" class="lem">

**Lemma 1** (Symbol identity and two-sided bounds). *$`N(s+\tfrac12)c(s+\tfrac12)=-N(s)`$ for $`\sin(\pi s)\ne0`$, $`s\ne-1`$. $`N`$ is analytic on $`\operatorname{Re}s>-1`$, its zeros there are the half-integers, and for every compact $`[a,b]\subset(-\tfrac12,\tfrac12)`$ there are $`0<m\le M`$ with $`m(1+|t|)^{2x+3/2}\le|N(x+it)|\le M(1+|t|)^{2x+3/2}`$ for all $`x\in[a,b]`$, $`t\in\mathbb{R}`$. The upper bound $`|N(x+it)|\le M(1+|t|)^{2x+3/2}`$ holds, with $`M=M(a,b)`$, for every compact $`[a,b]\subset(-1,\infty)`$.*

</div>

*Proof.* $`\cos(\pi s+\tfrac{\pi}{2})=-\sin(\pi s)`$ and $`\Gamma(2s+3)=(2s+2)\Gamma(2s+2)`$ give $`N(s+\tfrac12)=-\sin(\pi s)(2s+2)\Gamma(2s+2)/\pi`$, while $`c(s+\tfrac12)=-\tan(\pi s+\tfrac{\pi}{2})/(2s+2)=\cot(\pi s)/(2s+2)`$; the product is $`-\cos(\pi s)\Gamma(2s+2)/\pi`$. $`\Gamma(2s+2)`$ is analytic and zero-free on $`\operatorname{Re}s>-1`$, and $`\cos(\pi s)`$ vanishes exactly at the half-integers. For the bounds, $`|\cos(\pi(x+it))|^2=\cos^2(\pi x)+\sinh^2(\pi t)`$, and Stirling’s formula $`|\Gamma(x'+iy)|=\sqrt{2\pi}\,|y|^{x'-1/2}e^{-\pi|y|/2}(1+O(|y|^{-1}))`$, uniform for $`x'`$ in compact sets, applied with $`x'=2x+2`$, $`y=2t`$, gives $`|N(x+it)|=c_x|t|^{2x+3/2}(1+O(|t|^{-1}))`$ as $`|t|\to\infty`$ with $`c_x`$ continuous and positive: the factors $`e^{\pi|t|}`$ and $`e^{-\pi|t|}`$ cancel. On the remaining compact set $`|t|\le t_0`$, $`x\in[a,b]`$, $`|N|`$ is continuous and non-vanishing. The upper bound uses only the Stirling asymptotics and continuity of $`N`$, not $`N\ne0`$, so it holds for $`x`$ in any compact subset of $`(-1,\infty)`$. $`\square`$

By Lemma <a href="#lem:conj_symbol" data-reference-type="ref" data-reference="lem:conj_symbol">1</a> with $`x=\sigma`$, $`\mathcal{N}:H^p_\sigma\to L^2_\sigma(\mathbb{R})`$ is an isomorphism, and $`\varphi\mapsto\varphi_N`$, defined by $`\psi_{\varphi_N}:=N\psi_\varphi`$, is a bijection of $`\mathcal{S}_\Sigma`$ ($`N`$ and $`1/N`$ are analytic and polynomially bounded on $`\Sigma'`$ by Lemma <a href="#lem:conj_symbol" data-reference-type="ref" data-reference="lem:conj_symbol">1</a>). By <a href="#eq:conj_parseval" data-reference-type="eqref" data-reference="eq:conj_parseval">[eq:conj_parseval]</a>, $`\langle\mathcal{N}f,\varphi\rangle=\langle f,\varphi_N\rangle`$ for $`f\in H^p_\sigma`$.

<div id="lem:conj_domain" class="lem">

**Lemma 2** (Conjugation and domains). *For $`k\in H^p_\sigma`$ and $`\varphi\in\mathcal{S}_\Sigma`$,
``` math
\begin{equation}
\label{eq:conj_weak}
\langle M_\sigma\mathcal{N}k,\varphi\rangle=\langle Ak,\varphi_N\rangle,\qquad
\langle Ak,\chi\rangle:=\langle k,2\chi'\rangle-\langle uk,\chi\rangle .
\end{equation}
```
Consequently $`\mathcal{N}k\in\mathcal{D}(M_\sigma)`$ if and only if $`Ak\in H^p_\sigma`$, and then $`M_\sigma\mathcal{N}k=\mathcal{N}Ak`$.*

</div>

*Proof.* For $`G\in L^2_\sigma`$ the distribution $`M_\sigma G`$ is $`\langle M_\sigma G,\varphi\rangle=\langle G,2\varphi'\rangle+\langle uT_cG,\varphi\rangle`$, $`\varphi\in C_c^\infty`$. Since $`G\in L^2_\sigma`$ and $`uT_cG\in L^2_{\sigma-1/2}`$, the right-hand side, and $`\langle F,\varphi\rangle`$ for $`F\in L^2_\sigma`$, are continuous in the norm $`\|e^{\sigma z}\varphi'\|_{L^2}+\|e^{\sigma z}\varphi\|_{L^2}+\|e^{(\sigma-1/2)z}\varphi\|_{L^2}`$, in which $`C_c^\infty`$ is dense in $`\mathcal{S}_\Sigma`$ (cut off); so the formula, and any identity $`M_\sigma G=F\in L^2_\sigma`$, extend to $`\varphi\in\mathcal{S}_\Sigma`$. The same extension applies to $`\langle Ak,\chi\rangle`$ and to any identity $`Ak=f\in H^p_\sigma`$. The transform of $`2\varphi'`$ in the sense of <a href="#eq:conj_parseval" data-reference-type="eqref" data-reference="eq:conj_parseval">[eq:conj_parseval]</a> is $`-2s\psi(s)`$, and the transform of $`uT_cG`$ on $`\operatorname{Re}s=\sigma-\tfrac12`$ is $`c(s+\tfrac12)\widehat{G}(s+\tfrac12)`$. With $`G=\mathcal{N}k`$, Lemma <a href="#lem:conj_symbol" data-reference-type="ref" data-reference="lem:conj_symbol">1</a> gives $`c(s+\tfrac12)\widehat{G}(s+\tfrac12)=c(s+\tfrac12)N(s+\tfrac12)\widehat{k}(s+\tfrac12)=-N(s)\,\widehat{uk}(s)`$ on that line ($`uk\in L^2_{\sigma-1/2}`$ because $`k\in L^2_\sigma`$). Hence
``` math
\begin{align*}
\langle M_\sigma\mathcal{N}k,\varphi\rangle
&=\frac{1}{2\pi}\!\int_{\operatorname{Re}s=\sigma}\!\widehat{k}(s)\,(-2s)\,N(s)\psi(s)\,dt
-\frac{1}{2\pi}\!\int_{\operatorname{Re}s=\sigma-\frac12}\!\widehat{uk}(s)\,N(s)\psi(s)\,dt\\
&=\langle k,2\varphi_N'\rangle-\langle uk,\varphi_N\rangle ,
\end{align*}
```
which is <a href="#eq:conj_weak" data-reference-type="eqref" data-reference="eq:conj_weak">[eq:conj_weak]</a>. If $`Ak=f\in H^p_\sigma`$, then $`\langle M_\sigma\mathcal{N}k,\varphi\rangle=\langle f,\varphi_N\rangle=\langle\mathcal{N}f,\varphi\rangle`$, so $`M_\sigma\mathcal{N}k=\mathcal{N}f\in L^2_\sigma`$. Conversely, if $`M_\sigma\mathcal{N}k=F\in L^2_\sigma`$, put $`f:=\mathcal{N}^{-1}F\in H^p_\sigma`$; for $`\chi\in C_c^\infty`$ choose $`\varphi\in\mathcal{S}_\Sigma`$ with $`\varphi_N=\chi`$. Then $`\langle Ak,\chi\rangle=\langle F,\varphi\rangle=\langle\mathcal{N}f,\varphi\rangle=\langle f,\chi\rangle`$, so $`Ak=f`$. $`\square`$

<div id="lem:conj_mult" class="lem">

**Lemma 3** (Translations and smooth multipliers on $`H^p_\sigma`$). *(a) $`\|k(\cdot-h)\|_{H^p_\sigma}=e^{-\sigma h}\|k\|_{H^p_\sigma}`$, and likewise on $`L^2_\sigma`$. (b) There is $`C_p<\infty`$ such that $`\|\Phi k\|_{H^p_\sigma}\le C_p\|\Phi\|_{C^3_b}\|k\|_{H^p_\sigma}`$ for every $`\Phi\in C^3_b(\mathbb{R})`$; the multiplier norm of $`\Phi`$ on $`H^p_\sigma`$ is unchanged if $`\Phi`$ is translated. (c) $`\Phi(z):=\exp(-e^{-z/2})`$ lies in $`C_b^\infty(\mathbb{R})`$.*

</div>

*Proof.* $`k\in H^p_\sigma`$ iff $`e^{-\sigma z}k\in H^p(\mathbb{R})`$, with equal norms, because $`\widehat{k}(\sigma+it)`$ is the Fourier transform of $`e^{-\sigma z}k`$. (a) follows since $`e^{-\sigma z}k(z-h)=e^{-\sigma h}(e^{-\sigma\cdot}k)(z-h)`$. For (b), multiplication by $`\Phi`$ commutes with $`e^{-\sigma z}`$, is bounded on $`L^2`$ by $`\|\Phi\|_\infty`$ and on $`H^3`$ by a multiple of $`\|\Phi\|_{C^3_b}`$ (Leibniz), hence on $`H^p`$, $`0\le p\le3`$, by interpolation \[?\]; translation invariance follows from (a). For (c), $`\Phi^{(j)}=P_j(u)e^{-u}`$ with $`P_j`$ a polynomial, and $`\sup_{u>0}|P_j(u)|e^{-u}<\infty`$. $`\square`$

#### Proof of Theorem <a href="#thm:conjugation" data-reference-type="ref" data-reference="thm:conjugation">1</a>.

Item 1 is Lemma <a href="#lem:conj_symbol" data-reference-type="ref" data-reference="lem:conj_symbol">1</a> and item 2 is Lemma <a href="#lem:conj_domain" data-reference-type="ref" data-reference="lem:conj_domain">2</a>.

*Item 3: the semigroup.* Write $`x(\tau):=1-e^{-\tau}`$, $`\Phi_x(z):=\exp(-xe^{-z/2})=\Phi(z-2\ln x)`$ for $`x>0`$, $`\Phi_0:=1`$, so that $`T(\tau)k=(\Phi_{x(\tau)}k)(\cdot-2\tau)`$. The semigroup law $`T(s)T(t)=T(s+t)`$ is the identity $`x(t)+e^{-t}x(s)=x(s+t)`$ ($`T(0)=I`$ is $`x(0)=0`$). By Lemma <a href="#lem:conj_mult" data-reference-type="ref" data-reference="lem:conj_mult">3</a>, $`\|T(\tau)\|_{H^p_\sigma\to H^p_\sigma}\le C_\Phi e^{-2\sigma\tau}`$ with $`C_\Phi:=\|\Phi\|_{\mathrm{mult}(H^p_\sigma)}`$ independent of $`\tau`$. Strong continuity at $`\tau=0`$: for $`k\in C_c^\infty`$, $`(\Phi_{x}-1)k\to0`$ in $`H^3`$ as $`x\to0^+`$ (because $`xe^{-z/2}\to0`$ in $`C^3`$ on $`\operatorname{supp}k`$; on a fixed compact support the $`H^3`$ norm dominates the $`H^p_\sigma`$ norm since $`p<3`$, and the subsequent translation costs only the factor $`e^{-2\sigma\tau}`$) and $`k(\cdot-2\tau)\to k`$ in $`H^p_\sigma`$; the uniform bound and density of $`C_c^\infty`$ in $`H^p_\sigma`$ give $`T(\tau)k\to k`$ for all $`k`$. So $`T`$ is a $`C_0`$-semigroup on $`H^p_\sigma`$; let $`B`$ be its generator.

*$`B=A`$.* For $`k\in\mathcal{D}(B)`$ and $`\chi\in C_c^\infty`$, $`\langle T(\tau)k,\chi\rangle=\langle k,\Phi_{x(\tau)}\,\chi(\cdot+2\tau)\rangle`$, and $`\tau^{-1}\bigl(\Phi_{x(\tau)}\chi(\cdot+2\tau)-\chi\bigr)\to2\chi'-u\chi`$ uniformly with supports in a fixed compact set (since $`x'(0)=1`$ and $`\partial_x\Phi_x=-u\Phi_x`$). Hence $`\langle Bk,\chi\rangle=\langle k,2\chi'\rangle-\langle uk,\chi\rangle`$, i.e. $`Bk=Ak\in H^p_\sigma`$: $`B\subset A`$. For $`\operatorname{Re}\lambda>-2\sigma`$, $`\lambda-B`$ is onto $`H^p_\sigma`$ \[?, Thm. II.1.10\], while $`\lambda-A`$ is injective: a distribution with $`2k'+(\lambda+u)k=0`$ is $`k=Ce^{-\lambda z/2}\exp(+e^{-z/2})`$, which is not in $`L^2_\sigma`$ unless $`C=0`$. Therefore $`A=B`$.

*Transfer to $`L^2_\sigma`$ and the norm.* By item 2, $`M_\sigma=\mathcal{N}A\mathcal{N}^{-1}`$ generates $`S(\tau)=\mathcal{N}T(\tau)\mathcal{N}^{-1}`$. Let $`U_h:=e^{\sigma h}\,(\text{translation by }h)`$, a unitary on $`L^2_\sigma`$ that commutes with $`\mathcal{N}`$. Then $`S(\tau)=e^{-2\sigma\tau}\,U_{2\tau}\,\mathcal{N}\Phi_{x(\tau)}\mathcal{N}^{-1}`$ and $`U_h\,\mathcal{N}\Phi_x\mathcal{N}^{-1}\,U_h^{-1}=\mathcal{N}\Phi_{xe^{h/2}}\mathcal{N}^{-1}`$, so $`C_*(\sigma):=\|\mathcal{N}\Phi_x\mathcal{N}^{-1}\|_{L^2_\sigma\to L^2_\sigma}`$ does not depend on $`x\in(0,\infty)`$ and $`\|S(\tau)\|=C_*(\sigma)e^{-2\sigma\tau}`$ for every $`\tau>0`$. Finiteness: $`C_*\le(M/m)C_\Phi`$ with $`m,M`$ from Lemma <a href="#lem:conj_symbol" data-reference-type="ref" data-reference="lem:conj_symbol">1</a> at $`x=\sigma`$. $`C_*\ge1`$ because $`S(\tau)\to I`$ strongly as $`\tau\to0^+`$.

*Item 4: resolvent.* For $`\operatorname{Re}\lambda>-2\sigma`$, $`(\lambda-M_\sigma)^{-1}=\int_0^\infty e^{-\lambda\tau}S(\tau)\,d\tau`$ \[?, Thm. II.1.10\], whose norm is at most $`C_*(\sigma)/(\operatorname{Re}\lambda+2\sigma)`$.

*Item 4: spectrum.* It suffices to treat $`A`$ on $`H^p_\sigma`$. By the injectivity argument above, which did not use the sign of $`\operatorname{Re}\lambda+2\sigma`$, $`A`$ has no eigenvalue. Let $`\operatorname{Re}\lambda<-2\sigma`$ and $`E(z):=e^{\lambda z/2}\exp(-e^{-z/2})`$. Then $`e^{\sigma z}E\in L^2(\mathbb{R})`$ (exponential decay at $`+\infty`$ because $`\sigma+\tfrac12\operatorname{Re}\lambda<0`$, double-exponential decay at $`-\infty`$), so $`\ell(f):=\int fE\,dz`$ is a bounded, non-zero functional on $`L^2_\sigma\supset H^p_\sigma`$, non-zero on $`C_c^\infty\subset H^p_\sigma`$. For $`k\in\mathcal{D}(A)`$ and $`f=(\lambda-A)k=2k'+(\lambda+u)k`$, $`E'=\tfrac12(\lambda+u)E`$ gives $`(kE)'=\tfrac12fE`$. Since $`p>\tfrac32`$, $`e^{-\sigma z}k\in C^1`$ tends to $`0`$ at $`\pm\infty`$; thus $`|kE|=o(e^{(\sigma+\operatorname{Re}\lambda/2)z})\to0`$ as $`z\to+\infty`$ and $`kE\to0`$ as $`z\to-\infty`$, and $`\ell(f)=2[kE]_{-\infty}^{\infty}=0`$. So the range of $`\lambda-A`$ lies in the proper closed subspace $`\ker\ell`$: every $`\lambda`$ with $`\operatorname{Re}\lambda<-2\sigma`$ is in the spectrum, and so is the line $`\operatorname{Re}\lambda=-2\sigma`$ because the spectrum is closed. The open half-plane $`\operatorname{Re}\lambda>-2\sigma`$ is in the resolvent set by the previous step. $`\square`$

#### Proof of Proposition <a href="#prop:energy_form" data-reference-type="ref" data-reference="prop:energy_form">1</a>.

*Core.* $`C_c^\infty\subset\mathcal{D}(A)`$ (if $`k\in C_c^\infty`$ then $`Ak\in C_c^\infty`$), $`C_c^\infty`$ is dense in $`H^p_\sigma`$, and $`T(\tau)C_c^\infty\subset C_c^\infty`$. A dense, semigroup-invariant subspace of the domain is a core \[?, Prop. II.1.7\]; so $`C_c^\infty`$ is a core for $`A`$ and $`\mathcal{N}C_c^\infty`$ is a core for $`M_\sigma`$.

*Identity.* Let $`G=\mathcal{N}k`$, $`k\in C_c^\infty`$. Then $`\widehat{k}`$ is entire with $`\sup_{a\le\operatorname{Re}s\le b}|s|^j|\widehat{k}(s)|<\infty`$ for all $`j`$ and all $`a<b`$, $`\widehat{G}=N\widehat{k}`$ is analytic on $`\operatorname{Re}s>-1`$, and by Lemma <a href="#lem:conj_domain" data-reference-type="ref" data-reference="lem:conj_domain">2</a> $`\widehat{M_\sigma G}(s)=N(s)\bigl(-2s\,\widehat{k}(s)-\widehat{k}(s+\tfrac12)\bigr)`$ on $`\operatorname{Re}s=\sigma`$. The term $`(-2s+2\sigma)|\widehat{G}(s)|^2=-2it\,|\widehat{G}|^2`$ is purely imaginary, so
``` math
\begin{gather*}
\operatorname{Re}\langle(M_\sigma+2\sigma)G,G\rangle_{L^2_\sigma}
=\operatorname{Re}\frac{1}{2\pi i}\int_{\operatorname{Re}s=\sigma}J(s)\,ds,\\
J(s):=-N(s)\,\widehat{k}(s+\tfrac12)\,\widehat{G}^*(2\sigma-s),\qquad \widehat{G}^*(s):=\overline{\widehat{G}(\bar s)},
\end{gather*}
```
because $`\overline{\widehat{G}(s)}=\widehat{G}^*(2\sigma-s)`$ on $`\operatorname{Re}s=\sigma`$. $`J`$ is analytic on $`-1<\operatorname{Re}s<2\sigma+1`$ and decays faster than any power on vertical lines, uniformly for $`\operatorname{Re}s\in[\sigma-\tfrac14,\sigma]`$ (the factors $`N(s)`$ and $`\widehat{G}^*(2\sigma-s)=\overline{N(2\sigma-\bar s)\widehat{k}(2\sigma-\bar s)}`$ are polynomially bounded by the upper bound of Lemma <a href="#lem:conj_symbol" data-reference-type="ref" data-reference="lem:conj_symbol">1</a>, with real parts in $`[\sigma-\tfrac14,\sigma+\tfrac14]\subset(-1,\infty)`$, and $`\widehat{k}`$ decays rapidly); so the contour may be moved to $`\operatorname{Re}s=\sigma-\tfrac14`$. There, with $`w:=s+\tfrac12=\sigma+\tfrac14+it`$, one has $`2\sigma-s=\bar w`$, hence $`\widehat{G}^*(2\sigma-s)=\overline{\widehat{G}(w)}`$, and by Lemma <a href="#lem:conj_symbol" data-reference-type="ref" data-reference="lem:conj_symbol">1</a> $`-N(s)\widehat{k}(s+\tfrac12)=-N(w-\tfrac12)\widehat{k}(w)=c(w)N(w)\widehat{k}(w)=c(w)\widehat{G}(w)`$ for $`w\ne\tfrac12`$. Thus $`J=c(w)|\widehat{G}(w)|^2`$ (at $`w=\tfrac12`$, which occurs only for $`\sigma=\tfrac14`$, $`t=0`$, $`J=0`$ since $`N(\tfrac12)=0`$), which is item 1. The formula for $`\operatorname{Re}c`$ follows from $`\tan(a+ib)=\dfrac{\sin 2a+i\sinh 2b}{\cos 2a+\cosh 2b}`$ with $`a=\pi x`$, $`b=\pi t`$, and $`\dfrac{1}{2w+1}=\dfrac{(2x+1)-2it}{|2w+1|^2}`$.

*Item 2.* For $`0<x<\tfrac12`$ the numerator $`(2x+1)\sin(2\pi x)+2t\sinh(2\pi t)`$ and the factor $`\cos(2\pi x)+\cosh(2\pi t)`$ are positive; for $`x=\tfrac12`$, $`\operatorname{Re}c(\tfrac12+it)=-2t\sinh(2\pi t)/\bigl((\cosh(2\pi t)-1)|2+2it|^2\bigr)<0`$ for $`t\ne0`$. So for $`\sigma\le\tfrac14`$ the right side of item 1 is $`\le0`$ on the core. If $`G\in\mathcal{D}(M_\sigma)`$, choose $`G_n`$ in the core with $`G_n\to G`$ and $`M_\sigma G_n\to M_\sigma G`$ in $`L^2_\sigma`$; the inequality $`\operatorname{Re}\langle M_\sigma G_n,G_n\rangle_{L^2_\sigma}\le-2\sigma\|G_n\|^2`$ passes to the limit. For $`G\in\mathcal{D}(M_\sigma)`$, $`S(\tau)G\in\mathcal{D}(M_\sigma)`$ and $`\tau\mapsto S(\tau)G`$ is $`C^1`$ \[?, Lemma II.1.3\], so $`\frac{d}{d\tau}\|S(\tau)G\|^2=2\operatorname{Re}\langle M_\sigma S(\tau)G,S(\tau)G\rangle_{L^2_\sigma}\le-4\sigma\|S(\tau)G\|^2`$ and $`\|S(\tau)G\|\le e^{-2\sigma\tau}\|G\|`$; by density of $`\mathcal{D}(M_\sigma)`$, $`\|S(\tau)\|\le e^{-2\sigma\tau}`$; with $`C_*\ge1`$ from Theorem <a href="#thm:conjugation" data-reference-type="ref" data-reference="thm:conjugation">1</a> this gives $`C_*(\sigma)=1`$.

*Item 3.* Let $`\sigma>\tfrac14`$, $`x:=\sigma+\tfrac14\in(\tfrac12,\tfrac34)`$ and $`q(t):=\operatorname{Re}c(x+it)\,|N(x+it)|^2`$. Then $`q`$ is continuous and polynomially bounded (upper bound of Lemma <a href="#lem:conj_symbol" data-reference-type="ref" data-reference="lem:conj_symbol">1</a>; $`\operatorname{Re}c(x+it)`$ is bounded in $`t`$ because $`x\notin\tfrac12+\mathbb{Z}`$), and $`q(0)=c(x)N(x)^2>0`$ ($`c(x)>0`$ on $`(\tfrac12,1)`$; $`N(x)\ne0`$). Fix a real $`\eta\in C_c^\infty`$, $`\eta\not\equiv0`$, and put $`k_R(z):=e^{xz}\eta(z/R)`$, so $`\widehat{k_R}(x+it)=R\,\widehat{\eta}_0(Rt)`$ with $`\widehat{\eta}_0(t)=\int\eta(z)e^{-itz}dz`$. By item 1 and dominated convergence,
``` math
\operatorname{Re}\langle(M_\sigma+2\sigma)\mathcal{N}k_R,\mathcal{N}k_R\rangle_{L^2_\sigma}
=\frac{R}{2\pi}\int q(t/R)\,|\widehat{\eta}_0(t)|^2\,dt=\frac{R}{2\pi}\bigl(q(0)\|\widehat{\eta}_0\|_{L^2}^2+o(1)\bigr)>0
```
for $`R`$ large. For such $`G=\mathcal{N}k_R\in\mathcal{D}(M_\sigma)`$ the function $`f(\tau):=e^{4\sigma\tau}\|S(\tau)G\|^2`$ has $`f'(0)=2\operatorname{Re}\langle(M_\sigma+2\sigma)G,G\rangle_{L^2_\sigma}>0`$, so $`e^{2\sigma\tau}\|S(\tau)G\|>\|G\|`$ for small $`\tau>0`$ and $`C_*(\sigma)>1`$. Since $`\|S(\tau)\|=C_*e^{-2\sigma\tau}\to C_*>1`$ as $`\tau\to0^+`$, no bound $`\|S(\tau)\|\le e^{\omega\tau}`$ can hold. (The form also takes negative values for $`\sigma>\tfrac14`$: replacing $`\eta(z/R)`$ by $`e^{i\omega z}\eta(z/R)`$ gives the limit $`\frac{R}{2\pi}q(\omega)\|\widehat{\eta}_0\|^2_{L^2}`$, and $`q(\omega)<0`$ once $`2\omega\sinh(2\pi\omega)>(2x+1)|\sin(2\pi x)|`$.) $`\square`$

#### Closed-form test family.

For $`k_0=u^ae^{-bu}`$ ($`a>0`$, $`\operatorname{Re}b>0`$), $`\widehat{k_0}(s)=2\Gamma(2s+a)b^{-2s-a}`$ and $`T(\tau)k_0=e^{a\tau}u^a\exp(-(b+x(\tau))e^{\tau}u)`$, so $`\widehat{S(\tau)\mathcal{N}k_0}(s)=N(s)\,e^{-2s\tau}\,2\Gamma(2s+a)\,(b+1-e^{-\tau})^{-2s-a}`$. This is the datum used in the comparison with $`\exp(\tau M_\sigma)`$ in Section <a href="#sec:numerics" data-reference-type="ref" data-reference="sec:numerics">5</a>, item (2).

# Pure-step solutions: the $`s`$-clock and the proof of the Main Theorem

This appendix proves the Main Theorem (Theorem <a href="#thm:purestep" data-reference-type="ref" data-reference="thm:purestep">2</a>). Throughout, all functions are real valued, $`z=\ln w`$ with $`w=X-1`$ (or $`w=\lambda v`$ after the dilation of §<a href="#sec:E_reduction" data-reference-type="ref" data-reference="sec:E_reduction">9.1</a>), $`D:=\partial_z=w\partial_w`$, $`\langle\xi\rangle:=(1+\xi^2)^{1/2}`$, and $`C`$ denotes a constant depending only on the fixed numerology of the problem (never on $`\varepsilon,\delta,s`$), which may change from line to line.

## Reduction to an autonomous problem

For $`G`$ defined on $`(0,\infty)`$ put
``` math
\begin{gather*}
(QG)(v):=\frac1v\int_0^vH\bigl[y^{-1/2}G\bigr](1+y)\,dy,\qquad
a(G):=-\frac1\pi\int_0^\infty y^{-3/2}G(y)\,dy,\\
V_G:=-\frac1\pi\int_0^\infty y^{-1/2}\ln\!\Bigl(1+\frac1y\Bigr)G(y)\,dy,
\end{gather*}
```
where $`H[f](x)=\frac1\pi\operatorname{p.v.}\!\int f(t)(x-t)^{-1}dt`$ (this is the convention under which $`\bar U_X=H[\bar\Omega]=-(1-X)^{-1/2}\mathbf 1_{X<1}`$ for the profile). The following lemma records the pure-step reduction.

<div id="lem:E_reduction" class="lem">

**Lemma 4** (Pure-step equation and $`s`$-clock). **(a)* Let $`\Omega=v^{-1/2}(1+G(v,\tau))\mathbf 1_{v>0}`$, $`\Theta=\frac\pi2\mathbf 1_{v>0}`$ ($`v=X-1`$), with $`G(\cdot,\tau)`$ decaying at $`v\to0^+`$ and $`v\to\infty`$ fast enough for the integrals defining $`QG,V_G,a(G)`$ to converge, $`U_X=H[\Omega]`$, $`U(0)=0`$, and $`c_l=-U(1)`$, $`c_\omega=-c_l/2`$. Then $`U(1)=-2+V_G`$, i.e. $`c_l=2-V_G`$, and on $`\{v>0\}`$ the first equation of <a href="#eq:dyn" data-reference-type="eqref" data-reference="eq:dyn">[eq:dyn]</a> is equivalent to
``` math
\begin{equation}
\label{eq:E_phys}
G_\tau+\bigl(2-V_G+QG\bigr)\,vG_v-\tfrac12(QG)(1+G)=0 ,
\end{equation}
```
while the $`\Theta`$-equation holds in $`\mathcal D'(\mathbb R)`$ because $`(U+c_lX)(1)=0`$.*

**(b)* Let $`\widetilde G(w,s)`$ solve
``` math
\begin{equation}
\label{eq:E_sclock}
\widetilde G_s=\tfrac12Q\widetilde G+\mathcal P(\widetilde G),\qquad \mathcal P(G):=-(QG)\,DG+\tfrac12(QG)\,G,\qquad s\in[0,s_\infty),
\end{equation}
```
and let $`r:[0,s_\infty)\to(0,1]`$ solve $`r'(s)=-1+\frac12V_{\widetilde G(\cdot,s)}(r^2)`$, $`r(0)=1`$, with $`r(s)\downarrow0`$ as $`s\uparrow s_\infty`$ \[here $`V_{\widetilde G}(r^2)`$ is a shorthand for $`-\frac{1}{\pi r}\int_0^\infty w^{-1/2}\ln(1+r^2/w)\widetilde G(w)\,dw`$\]. Put $`\tau(s):=\int_0^s ds'/r(s')`$, $`\lambda(\tau):=r(s(\tau))^2`$ and $`G(v,\tau):=\widetilde G(\lambda(\tau)v,s(\tau))`$. Then $`G`$ solves <a href="#eq:E_phys" data-reference-type="eqref" data-reference="eq:E_phys">[eq:E_phys]</a> for $`\tau\in[0,\tau(s_\infty))`$, $`V_{G(\cdot,\tau)}=V_{\widetilde G(\cdot,s)}(r^2)`$, and $`\lambda(\tau)=\exp\bigl(-\int_0^\tau(2-V_G)\bigr)`$. The same holds in the sense of distributions if $`\widetilde G`$ is a distributional solution of <a href="#eq:E_sclock" data-reference-type="eqref" data-reference="eq:E_sclock">[eq:E_sclock]</a>.*

</div>

<div class="proof">

*Proof.* (a) For $`v>0`$, $`H[v^{-1/2}\mathbf 1_{v>0}]=0`$ on $`\{v>0\}`$ (because $`\bar U=-2`$ there), so $`U_X=H[v^{-1/2}G]`$ on $`\{v>0\}`$. With $`W:=U+c_lX`$ and $`W(1)=U(1)+c_l=0`$ we get $`W(1+v)=c_lv+\int_0^vH[y^{-1/2}G](1+y)dy=v(c_l+QG)`$. Moreover $`U(1)=\int_0^1U_X\,dX=\int_0^1H[\bar\Omega+v^{-1/2}G]\,dX=-2-\frac1\pi\int_0^\infty t^{-1/2}G(t)\int_0^1\frac{dX}{t+1-X}\,dt=-2+V_G`$ (using $`\int_0^1\frac{dX}{t+1-X}=\ln\frac{t+1}{t}`$ and $`H[\bar\Omega](X)=-(1-X)^{-1/2}`$ for $`X<1`$, whose integral over $`(0,1)`$ is $`-2`$). Inserting $`\Omega=v^{-1/2}(1+G)`$ into $`\Omega_\tau+W\Omega_X=c_\omega\Omega`$ and multiplying by $`v^{1/2}`$ gives $`G_\tau+WG_v-\frac{W}{2v}(1+G)=c_\omega(1+G)`$; with $`W=v(c_l+QG)`$ and $`c_\omega=-c_l/2`$ the terms containing $`c_l`$ cancel, which is <a href="#eq:E_phys" data-reference-type="eqref" data-reference="eq:E_phys">[eq:E_phys]</a>. For the $`\Theta`$-equation, $`\Theta_X=\frac\pi2\delta(X-1)`$ and $`W(1)=0`$.

\(b\) The change of variables $`w=\lambda v`$, $`\widetilde G(w,s)=G(v,\tau)`$, $`ds=\sqrt\lambda\,d\tau`$ gives $`G_\tau=-c_l\,w\widetilde G_w+\sqrt\lambda\,\widetilde G_s`$ if $`\lambda'/\lambda=-c_l`$. By the exact dilation covariance $`(Q[F(\lambda\,\cdot)])(v)=\sqrt\lambda\,(QF)(\lambda v)`$ (substitute $`t=t'/\lambda`$ in the Hilbert integral), <a href="#eq:E_phys" data-reference-type="eqref" data-reference="eq:E_phys">[eq:E_phys]</a> becomes $`\sqrt\lambda\,[\widetilde G_s+(Q\widetilde G)D\widetilde G-\frac12(Q\widetilde G)(1+\widetilde G)]=0`$, i.e. <a href="#eq:E_sclock" data-reference-type="eqref" data-reference="eq:E_sclock">[eq:E_sclock]</a>. The same substitution in $`V_G`$ gives $`V_G=V_{\widetilde G}(\lambda)`$ in the notation above with $`r=\sqrt\lambda`$. Finally $`dr/d\tau=r\,r'(s)=-\frac12r(2-V_G)`$ is equivalent to $`\lambda'/\lambda=-(2-V_G)=-c_l`$. ◻

</div>

## Mellin preliminaries

For $`f\in L^1_{\mathrm{loc}}(\mathbb R)`$ let $`\widehat f(m)=\int e^{-mz}f(z)\,dz`$ and $`L^2_\sigma=L^2(\mathbb R,e^{-2\sigma z}dz)`$; on the line $`\operatorname{Re}m=\sigma`$ Plancherel gives $`\|f\|^2_{L^2_\sigma}=\frac1{2\pi}\int|\widehat f(\sigma+i\xi)|^2d\xi`$. For real $`k\ge0`$, $`\|f\|^2_{H^k_\sigma}:=\frac1{2\pi}\int\langle\xi\rangle^{2k}|\widehat f(\sigma+i\xi)|^2d\xi`$ (equivalently $`f\in H^k_\sigma`$ iff $`e^{-\sigma z}f\in H^k(\mathbb R)`$). For $`k\in\{2,3,4\}`$ and the weights $`(c^{(2)}_m)_{m\le2}=(16,4,1)`$, $`(c^{(3)}_m)_{m\le3}=(64,16,4,1)`$, $`(c^{(4)}_m)_{m\le4}=(1296,216,36,6,1)`$ define the equivalent *hierarchical* norms $`\|f\|^2_{H^k_{\sigma;\mathrm h}}:=\sum_{m=0}^kc^{(k)}_m\|\partial_z^m(e^{-\sigma z}f)\|^2_{L^2(\mathbb R)}=\frac1{2\pi}\int W_k(\xi)^2|\widehat f(\sigma+i\xi)|^2d\xi`$, $`W_k(\xi)^2:=\sum_mc_m^{(k)}\xi^{2m}\asymp\langle\xi\rangle^{2k}`$. Put $`\mathcal J:=L^2_{1/4}\cap L^2_{5/8}`$, with norm $`\|F\|_{\mathcal J}:=\|F\|_{L^2_{1/4}}+\|F\|_{L^2_{5/8}}`$ and, for $`F\in\mathcal J`$, $`a(F)=-\frac1\pi\widehat F(\tfrac12)`$.

<div id="lem:E_twoline" class="lem">

**Lemma 5** (Two-line facts). **(i)* If $`F\in\mathcal J`$, then $`\widehat F`$ is holomorphic on $`\mathbb S:=\{\frac14<\operatorname{Re}m<\frac58\}`$, $`\sup_{\mu\in[1/4,5/8]}\|\widehat F(\mu+i\cdot)\|_{L^2}\le C\|F\|_{\mathcal J}`$, and $`|a(F)|\le\frac1\pi(\sqrt2\|F\|_{L^2_{1/4}}+2\|F\|_{L^2_{5/8}})`$. *(ii)* (contour shift) Let $`\Phi`$ be holomorphic on $`\mathbb S`$ with $`\sup_{\mu\in(1/4,5/8)}\|\Phi(\mu+i\cdot)\|_{L^2}<\infty`$ and with $`L^2`$ boundary traces on the two bounding lines. Then $`\frac1{2\pi i}\int_{\operatorname{Re}m=1/4}\Phi(m)e^{mz}dm=\frac1{2\pi i}\int_{\operatorname{Re}m=5/8}\Phi(m)e^{mz}dm`$ for a.e. $`z`$.*

</div>

<div class="proof">

*Proof.* (i) For $`\operatorname{Re}m=\mu\in(\frac14,\frac58)`$: $`\int_{z\ge0}|F|e^{-\mu z}\le\|F\|_{L^2_{1/4}}(\int_0^\infty e^{-2(\mu-1/4)z}dz)^{1/2}`$ and $`\int_{z\le0}|F|e^{-\mu z}\le\|F\|_{L^2_{5/8}}(\int_{-\infty}^0e^{2(5/8-\mu)z}dz)^{1/2}`$, so $`\widehat F`$ is an absolutely convergent holomorphic Laplace integral. Since $`e^{-2\mu z}\le e^{-z/2}+e^{-5z/4}`$, $`\|e^{-\mu z}F\|_{L^2}\le\|F\|_{\mathcal J}`$ and Plancherel gives the $`L^2`$ bound; the bound on $`a(F)`$ is the case $`\mu=\frac12`$ of the displayed estimates. (ii) Apply Cauchy’s theorem on $`[\frac14+\eta,\frac58-\eta]\times[-T,T]`$. By Fubini $`\int_{1/4}^{5/8}\!\int|\Phi(\mu+i\xi)|^2d\xi\,d\mu<\infty`$, so there are $`T_j\to\infty`$ with $`\int|\Phi(\mu\pm iT_j)|^2d\mu\to0`$; since $`|e^{mz}|\le e^{|z|}`$ on the strip the horizontal contributions vanish, and $`\eta\downarrow0`$ uses the trace hypothesis. ◻

</div>

#### The multiplier $`N`$.

Let $`N(m):=\cos(\pi m)\Gamma(2m+2)/\pi`$. For $`\sigma\in\{\frac14,\frac58\}`$ put $`p_\sigma:=2\sigma+\frac32`$ (so $`p_{1/4}=2`$, $`p_{5/8}=\frac{11}4`$) and $`A_\sigma(\xi):=|N(\sigma+i\xi)|`$.

<div id="lem:E_N" class="lem">

**Lemma 6** (Properties of $`N`$). **(i)* $`N`$ is holomorphic on $`\operatorname{Re}m>-1`$, real on the real axis, with simple zeros at $`m=-\frac12,\frac12,\frac32,\dots`$ and nowhere else; $`N'(\frac12)=-2`$. *(ii)* For $`\sigma\in\{\frac14,\frac58\}`$: $`C^{-1}\langle\xi\rangle^{p_\sigma}\le A_\sigma(\xi)\le C\langle\xi\rangle^{p_\sigma}`$, uniformly also for $`\mu\in[\frac14,\frac58]`$ in place of $`\sigma`$ when $`|\xi|\ge1`$ (with $`p_\mu=2\mu+\frac32`$). *(iii)* $`|\partial_\xi\ln A_\sigma(\xi)|\le C\langle\xi\rangle^{-1}`$. *(iv)* With $`\tilde c(\zeta):=\cot(\pi\zeta)/(2(\zeta+1))`$ (so $`\tilde c(\zeta)=c(\zeta+\frac12)`$): $`\tilde c(\zeta)N(\zeta+\frac12)=-N(\zeta)`$ wherever both sides are defined.*

</div>

<div class="proof">

*Proof.* (i) $`\cos(\pi m)`$ vanishes exactly at $`m\in\frac12+\mathbb Z`$; $`\Gamma(2m+2)`$ has no zeros and its poles are at $`m=-1,-\frac32,\dots`$. $`N'(\frac12)=-\pi\sin(\frac\pi2)\Gamma(3)/\pi=-2`$. (ii) Stirling \[?, §5.11\]: $`|\Gamma(x+iy)|=\sqrt{2\pi}|y|^{x-1/2}e^{-\pi|y|/2}(1+O(|y|^{-1}))`$ uniformly for $`x`$ in compact sets, so $`|\Gamma(2\mu+2+2i\xi)|=\sqrt{2\pi}(2|\xi|)^{2\mu+3/2}e^{-\pi|\xi|}(1+O(|\xi|^{-1}))`$, while $`|\cos(\pi(\mu+i\xi))|^2=\cos^2\pi\mu+\sinh^2\pi\xi=\frac14e^{2\pi|\xi|}(1+O(e^{-2\pi|\xi|}))`$. The product is $`\asymp|\xi|^{2\mu+3/2}`$ for $`|\xi|\ge1`$; on $`|\xi|\le1`$, $`A_\sigma`$ is continuous and positive ($`\sigma\ne\frac12`$). (iii) $`\partial_\xi\ln A_\sigma=-\operatorname{Im}(N'/N)(\sigma+i\xi)`$ and $`N'/N(m)=-\pi\tan(\pi m)+2\psi(2m+2)`$. For $`|\xi|\ge1`$: $`\operatorname{Im}\tan(\pi(\sigma+i\xi))=\frac{\sinh2\pi\xi}{\cos2\pi\sigma+\cosh2\pi\xi}=\operatorname{sgn}\xi\,(1+O(e^{-2\pi|\xi|}))`$ and, by Stirling for $`\psi`$, $`2\operatorname{Im}\psi(2\sigma+2+2i\xi)=2\arg(2\sigma+2+2i\xi)+O(|\xi|^{-1})=\pi\operatorname{sgn}\xi+O(|\xi|^{-1})`$. The $`\pm\pi`$ terms cancel, leaving $`O(|\xi|^{-1})`$; for $`|\xi|\le1`$ the quantity is continuous. (iv) $`\cot(\pi\zeta)\,(-\sin\pi\zeta)\,\Gamma(2\zeta+3)/(2(\zeta+1)\pi)=-\cos(\pi\zeta)\Gamma(2\zeta+2)/\pi`$, using $`\cos(\pi(\zeta+\frac12))=-\sin\pi\zeta`$ and $`\Gamma(2\zeta+3)=(2\zeta+2)\Gamma(2\zeta+2)`$. ◻

</div>

#### Operators $`N_\sigma`$, $`Q`$.

For $`\sigma\in\{\frac14,\frac58\}`$ let $`N_\sigma:H^{s}_\sigma\to H^{s-p_\sigma}_\sigma`$, $`\widehat{N_\sigma f}=N\widehat f`$ on $`\operatorname{Re}m=\sigma`$; by Lemma <a href="#lem:E_N" data-reference-type="ref" data-reference="lem:E_N">6</a>(ii) it is an isomorphism for every real $`s`$ (so $`N_\sigma^{-1}`$ is the multiplier $`1/N`$) and, $`N(\sigma-i\xi)=\overline{N(\sigma+i\xi)}`$, it maps real functions to real functions. If $`h\in\mathcal Y:=H^3_{1/4}\cap H^4_{5/8}`$ (so $`\widehat h`$ is holomorphic on $`\mathbb S`$ with $`L^2`$ traces, and $`N\widehat h\in L^2`$ on both lines), Lemma <a href="#lem:E_twoline" data-reference-type="ref" data-reference="lem:E_twoline">5</a>(ii) applied to $`\Phi=N\widehat h`$ gives $`N_{1/4}h=N_{5/8}h=:Nh`$ (its trace hypothesis holds: Lemma <a href="#lem:E_twoline" data-reference-type="ref" data-reference="lem:E_twoline">5</a>(i) applied to $`(2-\partial_z)^3h\in\mathcal J`$ bounds $`\langle\xi\rangle^3\widehat h(\mu+i\xi)`$ in $`L^2(d\xi)`$ uniformly for $`\mu\in[\frac14,\frac58]`$, while $`|N(\mu+i\xi)|\lesssim\langle\xi\rangle^{2\mu+3/2}\le\langle\xi\rangle^{11/4}`$), and $`\widehat{Nh}(\frac12)=N(\frac12)\widehat h(\frac12)=0`$, i.e. $`a(Nh)=0`$; moreover $`Nh\in\mathcal G:=H^1_{1/4}\cap H^{5/4}_{5/8}`$. (This is the sense in which the codimension-one condition is built into the formulation.) The operator $`Q`$ is the Mellin multiplier determined by
``` math
\begin{equation}
\label{eq:E_Qsymbol}
\widehat{QG}(\zeta)=\frac{\cot(\pi\zeta)}{\zeta+1}\,\widehat G(\zeta+\tfrac12),\qquad\operatorname{Re}\zeta=-\tfrac14 ,\quad G\in L^2_{1/4}.
\end{equation}
```
For $`G\in C_c^\infty(0,\infty)`$ this coincides with the integral formula of §<a href="#sec:E_reduction" data-reference-type="ref" data-reference="sec:E_reduction">9.1</a>: with $`f(t)=t^{-1/2}G(t)=\frac1{2\pi i}\int\widehat G(m)t^{m-1/2}dm`$ and the classical identity $`\frac1\pi\operatorname{p.v.}\int_0^\infty t^{\beta-1}(y-t)^{-1}dt=\cot(\pi\beta)y^{\beta-1}`$ ($`0<\operatorname{Re}\beta<1`$; \[?, 3.222.2\]) one finds $`H[f](y)=\frac1{2\pi i}\int\widehat G(m)(-\tan\pi m)y^{m-1/2}dm`$, and $`\frac1v\int_0^vy^{m-1/2}dy=v^{m-1/2}/(m+\frac12)`$. The multiplier <a href="#eq:E_Qsymbol" data-reference-type="eqref" data-reference="eq:E_Qsymbol">[eq:E_Qsymbol]</a> is bounded from $`L^2_{1/4}`$ to $`H^1_{-1/4}`$ (see Lemma <a href="#lem:E_Q" data-reference-type="ref" data-reference="lem:E_Q">7</a>), and is the definition of $`Q`$ on $`L^2_{1/4}`$, namely the unique continuous extension of the edge average from $`C_c^\infty(0,\infty)`$ (which is dense in $`L^2_{1/4}`$); by Lemma <a href="#lem:E_N" data-reference-type="ref" data-reference="lem:E_N">6</a>(iv), $`\frac12Q(Nh)=-N(uh)`$ with $`u:=e^{-z/2}`$, i.e. $`\widehat{\tfrac12 QG}(\zeta)=-N(\zeta)\widehat h(\zeta+\tfrac12)`$ for $`G=Nh`$.

<div id="lem:E_Q" class="lem">

**Lemma 7** ($`Q`$ on the two lines). *Let $`G\in\mathcal J`$ with $`a(G)=0`$ and $`b:=QG`$. Then $`b`$ is real if $`G`$ is, and: *(i)* for every $`s\ge0`$, $`\|b\|_{H^{s+1}_{-1/4}}\le C\|G\|_{H^{s}_{1/4}}`$ and $`\|b\|_{H^{s+1}_{1/8}}\le C\|G\|_{H^{s}_{5/8}}`$; the same function $`b`$ is obtained from the multiplier $`\cot(\pi\zeta)/(\zeta+1)`$ on the line $`\operatorname{Re}\zeta=\frac18`$ applied to $`\widehat G(\zeta+\frac12)`$ on $`\operatorname{Re}m=\frac58`$; *(ii)* for $`t\in\{1,2\}`$ and $`G\in H^{t-1}_{1/4}\cap H^{t-1}_{5/8}`$: $`b\in H^t(\mathbb R)`$ with $`\|b\|_{H^t(\mathbb R)}\le C(\|G\|_{H^{t-1}_{1/4}}+\|G\|_{H^{t-1}_{5/8}})`$; for $`t=2`$ also $`|b(z)|\le Ce^{-z/4}`$ ($`z\ge0`$), $`|b(z)|\le Ce^{z/8}`$ ($`z\le0`$), with $`C`$ times the same norm; *(iii)* $`\|b'\|_{L^2_{-1/4}}\le C\|G\|_{L^2_{1/4}}`$ and $`\|b'\|_{L^2_{1/8}}\le C\|G\|_{L^2_{5/8}}`$.*

</div>

<div class="proof">

*Proof.* On $`\operatorname{Re}\zeta=-\frac14`$: $`|\cot(\pi\zeta)|=1`$ exactly (since $`|\cot(x+iy)|^2=\frac{\cos^2x+\sinh^2y}{\sin^2x+\sinh^2y}`$ and $`x=-\frac\pi4`$) and $`|\zeta+1|\ge\frac34`$, $`\langle\xi\rangle|\zeta+1|^{-1}\le C`$; on $`\operatorname{Re}\zeta=\frac18`$: $`|\cot(\pi\zeta)|\le\cot\frac\pi8<2.5`$ and likewise $`\langle\xi\rangle|\zeta+1|^{-1}\le C`$. This gives the weighted bounds in (i) ($`\widehat G(\zeta+\frac12)`$ lives on $`\operatorname{Re}m=\frac14`$, resp. $`\frac58`$) and, using $`|\zeta|\le C\langle\xi\rangle`$, (iii). The function $`\Phi(\zeta)=\cot(\pi\zeta)\widehat G(\zeta+\frac12)/(\zeta+1)`$ is holomorphic on $`-\frac14<\operatorname{Re}\zeta<\frac18`$ except possibly for the simple pole of $`\cot`$ at $`\zeta=0`$, whose residue is $`\frac1{\pi}\widehat G(\frac12)=-a(G)=0`$; hence Lemma <a href="#lem:E_twoline" data-reference-type="ref" data-reference="lem:E_twoline">5</a>(ii) (with $`\zeta=m-\frac12`$) shows that the inverse transforms on the two lines agree. For (ii): $`e^{z/4}b\in H^t`$ and $`e^{-z/8}b\in H^t`$ by (i) (with $`s=t-1`$); write $`b=\chi b+(1-\chi)b`$ with $`\chi\in C^\infty`$, $`\chi=1`$ on $`[1,\infty)`$, $`\chi=0`$ on $`(-\infty,0]`$, and use that $`\chi e^{-z/4}`$, $`(1-\chi)e^{z/8}`$ have bounded derivatives. The pointwise bounds follow from $`H^1(\mathbb R)\subset L^\infty`$ applied to $`e^{z/4}b`$ and $`e^{-z/8}b`$. Reality: the symbol $`S(\zeta)=\cot(\pi\zeta)/(\zeta+1)`$ satisfies $`\overline{S(\zeta)}=S(\bar\zeta)`$, as does $`\widehat G(\zeta+\frac12)`$ for real $`G`$, so $`QG`$ is real. ◻

</div>

## Spaces, notion of solution, and the theorem

Let $`\mathcal Y:=H^3_{1/4}\cap H^4_{5/8}`$ with $`\|f\|_{\mathcal Y}^2:=\|f\|^2_{H^3_{1/4;\mathrm h}}+\|f\|^2_{H^4_{5/8;\mathrm h}}`$ (Hilbert space, inner product $`\langle\cdot,\cdot\rangle_{\mathcal Y}`$), and $`\mathcal Y_{\rm lo}:=H^2_{1/4}\cap H^3_{5/8}`$ with the analogous norm built from $`k=2`$ at $`\sigma=\frac14`$ and $`k=3`$ at $`\sigma=\frac58`$. For $`h\in\mathcal Y`$ put $`G:=Nh\in\mathcal G=H^1_{1/4}\cap H^{5/4}_{5/8}`$, $`b:=QG`$, and
``` math
\mathcal P(G)=-bDG+\tfrac12bG,\qquad \alpha(G):=a(\mathcal P(G)).
```
By Lemma <a href="#lem:E_Q" data-reference-type="ref" data-reference="lem:E_Q">7</a>, $`b\in H^2(\mathbb R)\subset C_0(\mathbb R)`$, so $`\mathcal P(G)\in\mathcal J`$ and $`\alpha(G)`$ is defined. Integrating by parts (the boundary terms $`e^{-z/2}bG`$ vanish at $`\pm\infty`$ by the pointwise bounds of Lemma <a href="#lem:E_Q" data-reference-type="ref" data-reference="lem:E_Q">7</a>(ii) and $`|G|\le Ce^{z/4}`$, $`Ce^{5z/8}`$ at $`+\infty,-\infty`$),
``` math
\begin{equation}
\label{eq:E_alpha}
\alpha(G)=-\frac1\pi\int_{\mathbb R}e^{-z/2}\,b'(z)\,G(z)\,dz=:\mathcal B(G,G),\qquad \mathcal B(G,G'):=-\frac1\pi\int e^{-z/2}(QG)'\,G'\,dz .
\end{equation}
```
Write $`\varphi_*(z):=\bigl(2\cosh\frac z2\bigr)^{-1}`$, $`\psi_{5/8}(z):=\varphi_*-e^{z/2}=-e^{3z/2}/(1+e^z)`$, and for $`\alpha\in L^\infty(0,T)`$
``` math
\begin{equation}
\label{eq:E_rk}
h_{\rm rk}[\alpha](s):=-\frac\pi2\int_0^se^{-u(s-s')}\alpha(s')\,ds'\;\varphi_*,\qquad(\partial_s+u)h_{\rm rk}=-\tfrac\pi2\alpha\varphi_*,\quad h_{\rm rk}(0)=0 .
\end{equation}
```
For $`f\in H^k_\sigma`$ with $`v=e^{-\sigma z}f`$ define the dissipation $`\mathsf D_{k,\sigma}(f):=\sum_{i\le k}c_i^{(k)}\int u\,|\partial^iv|^2dz`$ and $`\mathsf D(f):=\mathsf D_{3,1/4}(f)+\mathsf D_{4,5/8}(f)`$ (and $`\mathsf D_{\rm lo}`$ with $`(2,\frac14),(3,\frac58)`$).

<div id="def:E_solution" class="definition">

**Definition 1** (Solution of the $`s`$-clock problem). *Let $`0<T\le2`$ and $`h_0\in\mathcal Y`$. A *solution on $`[0,T]`$* is a measurable $`h\in L^\infty(0,T;\mathcal Y)`$ such that, with $`G:=Nh`$, $`\alpha(s):=\alpha(G(s))`$ and $`\tilde h:=h-h_{\rm rk}[\alpha]`$,*

1.  *$`h_s+uh=N_{1/4}^{-1}\mathcal P(Nh)`$ in $`\mathcal D'(\mathbb R\times(0,T))`$, and $`h(s)\to h_0`$ weakly in $`\mathcal Y`$ as $`s\downarrow0`$;*

2.  *(finite dissipation) $`\int_0^T\mathsf D_{\rm lo}(\tilde h(s))\,ds<\infty`$.*

*We write $`\mathcal S_T(h_0)`$ for the set of such solutions.*

</div>

The equation in (a) is meaningful: $`uh\in L^\infty_{\rm loc}`$ and $`N_{1/4}^{-1}\mathcal P(Nh)\in L^\infty(0,T;H^2_{1/4})`$. Solutions in this sense are distributional solutions of the $`s`$-clock equation: if $`h`$ is a solution, then $`\widetilde G:=Nh`$ satisfies $`\widetilde G_s=\frac12Q\widetilde G+\mathcal P(\widetilde G)`$ in $`\mathcal D'((0,\infty)\times(0,T))`$. Indeed, for $`\phi\in C_c^\infty(0,\infty)`$ let $`\vartheta:=\mathcal N^*\phi`$ be the function with $`\widehat\vartheta(\mu)=N(-\mu)\widehat\phi(\mu)`$. Since $`\widehat\phi`$ is entire and rapidly decaying on vertical lines and $`N`$ is holomorphic for $`\operatorname{Re}m>-1`$, $`\vartheta`$ is smooth with all derivatives $`O(e^{-Mz})`$ ($`M`$ arbitrary) at $`+\infty`$ and $`O(e^{(1-\epsilon)z})`$ at $`-\infty`$, hence an admissible test function in (a) (the pairings in (a) are absolutely convergent for such $`\vartheta`$, so the identity extends from $`C_c^\infty`$ to $`\vartheta`$ by multiplying with cut-offs $`\chi(z/n)`$ and dominated convergence); and Parseval on $`\operatorname{Re}m=\frac14`$ together with Lemma <a href="#lem:E_N" data-reference-type="ref" data-reference="lem:E_N">6</a>(iv) and <a href="#eq:E_Qsymbol" data-reference-type="eqref" data-reference="eq:E_Qsymbol">[eq:E_Qsymbol]</a> gives $`\int\widetilde G\phi=\int h\vartheta`$, $`\int\frac12(Q\widetilde G)\phi=-\int uh\vartheta`$ and $`\int\mathcal P(\widetilde G)\phi=\int(N_{1/4}^{-1}\mathcal P(\widetilde G))\vartheta`$. The converse implication is neither needed nor claimed.

<div id="thm:purestep" class="thm">

**Theorem 2** (Main Theorem, precise form). *There are $`\varepsilon_0,C_0,C_1>0`$ such that for every real $`h_0\in\mathcal Y`$ with $`\|h_0\|_{\mathcal Y}\le1`$ and every $`0<\varepsilon\le\varepsilon_0`$:*

1.  **(Existence and uniqueness for the $`s`$-clock problem.)* $`\mathcal S_2(\varepsilon h_0)\neq\emptyset`$; it contains an element $`h`$ with $`\sup_{0\le s\le2}\|h(s)\|_{\mathcal Y}\le C_0\varepsilon`$, $`\|h_{\rm rk}[\alpha](s)\|_{H^5_{5/8}}\le C_1\varepsilon^2s^{3/4}`$, $`h\in C([0,2];\mathcal Y_{\rm lo})`$, and $`\int_0^2\mathsf D(\tilde h)\,ds\le C_0\varepsilon^2`$. Any two elements of $`\mathcal S_T(\varepsilon h_0)`$, $`T\le2`$, coincide.*

2.  **(Horizon and physical solution.)* With $`\widetilde G=Nh`$ the ODE $`r'(s)=-1+\frac12V_{\widetilde G(s)}(r^2)`$, $`r(0)=1`$, has a unique solution on $`[0,s_\infty)`$, where $`s_\infty=1+O(\varepsilon)`$, $`r(s_\infty^-)=0`$, $`r'(s_\infty^-)=-1+O(\varepsilon)`$; the function $`G(v,\tau)=\widetilde G(\lambda v,s)`$ of Lemma <a href="#lem:E_reduction" data-reference-type="ref" data-reference="lem:E_reduction">4</a>(b) is defined for all $`\tau\in[0,\infty)`$, solves <a href="#eq:E_phys" data-reference-type="eqref" data-reference="eq:E_phys">[eq:E_phys]</a> in $`\mathcal D'`$, satisfies $`a(G(\cdot,\tau))\equiv0`$, and obeys $`\|G(\cdot,\tau)\|_{L^2_\sigma}\le C\varepsilon e^{-2\sigma\tau}`$ for every $`\sigma\in[\frac14,\frac58]`$.*

3.  **(Weak-edge balance.)* The pair $`\Omega=v^{-1/2}(1+G)\mathbf 1_{v>0}`$, $`\Theta=\frac\pi2\mathbf 1_{v>0}`$ satisfies the $`\Omega`$-equation of <a href="#eq:dyn" data-reference-type="eqref" data-reference="eq:dyn">[eq:dyn]</a> in $`\mathcal D'(\mathbb R\times(0,\infty))`$, the product $`U_X\Omega`$ being the Poisson-regularized one; there is no $`\delta(X-1)`$ defect (Proposition <a href="#prop:E_balance" data-reference-type="ref" data-reference="prop:E_balance">5</a>).*

</div>

## The rank-one correction

<div id="lem:E_Ncodim" class="lem">

**Lemma 8** (Range of $`N`$ on $`\mathcal Y`$). *$`N(\mathcal Y)=\{G\in\mathcal G:\ a(G)=0\}`$, where $`\mathcal G=H^1_{1/4}\cap H^{5/4}_{5/8}`$.*

</div>

<div class="proof">

*Proof.* “$`\subset`$” was shown above. Conversely let $`G\in\mathcal G`$ with $`a(G)=0`$. Since $`(2-\partial_z)G\in L^2_{1/4}\cap H^{1/4}_{5/8}\subset\mathcal J`$, Lemma <a href="#lem:E_twoline" data-reference-type="ref" data-reference="lem:E_twoline">5</a>(i) shows that $`\widehat G`$ is holomorphic on $`\mathbb S`$ with $`\langle\xi\rangle\widehat G(\mu+i\xi)`$ bounded in $`L^2(d\xi)`$ uniformly in $`\mu\in[\frac14,\frac58]`$, and $`\widehat G(\frac12)=-\pi a(G)=0`$. By Lemma <a href="#lem:E_N" data-reference-type="ref" data-reference="lem:E_N">6</a>(i) $`N`$ has in $`\overline{\mathbb S}`$ only the simple zero $`m=\frac12`$, so $`\Phi:=\widehat G/N`$ is holomorphic on $`\mathbb S`$, and by $`|N(\mu+i\xi)|\asymp\langle\xi\rangle^{2\mu+3/2}`$ it satisfies $`\langle\xi\rangle^3\Phi\in L^2(d\xi)`$ on $`\mu=\frac14`$ and $`\langle\xi\rangle^{4}\Phi\in L^2(d\xi)`$ on $`\mu=\frac58`$; moreover $`\sup_{1/4<\mu<5/8}\|\Phi(\mu+i\cdot)\|_{L^2}<\infty`$, because $`|N|\ge m>0`$ on the strip outside a disc around $`m=\frac12`$, $`|N(\mu+i\xi)|^{-1}\lesssim\langle\xi\rangle^{-3/2-2\mu}`$, and $`\Phi`$ is bounded on the disc. These give the $`L^2`$ traces and bounds required in Lemma <a href="#lem:E_twoline" data-reference-type="ref" data-reference="lem:E_twoline">5</a>(ii) the two inverse Mellin transforms coincide: $`h:=N_{1/4}^{-1}G=N_{5/8}^{-1}G\in H^3_{1/4}\cap H^4_{5/8}=\mathcal Y`$ and $`Nh=G`$. ◻

</div>

<div id="lem:E_shift" class="lem">

**Lemma 9** (Contour shift for $`N^{-1}`$). *Let $`F\in\mathcal J`$ and $`f_\sigma:=N_\sigma^{-1}F`$ ($`\sigma=\frac14,\frac58`$), i.e. $`\widehat f_\sigma=\widehat F/N`$ on $`\operatorname{Re}m=\sigma`$. Then
``` math
f_{1/4}+\tfrac\pi2a(F)\varphi_*=f_{5/8}+\tfrac\pi2a(F)\psi_{5/8}\qquad\text{in }L^2_{1/4}+L^2_{5/8}\text{ (as functions).}
```
In particular, if $`F=\mathcal P(Nh)`$ with $`h\in\mathcal Y`$, then $`\tilde f:=N_{1/4}^{-1}F+\frac\pi2a(F)\varphi_*\in\mathcal Y_{\rm lo}`$ (here $`F\in L^2_{1/4}\cap H^{1/4}_{5/8}`$, so $`N_{1/4}^{-1}F\in H^2_{1/4}`$ and $`N_{5/8}^{-1}F\in H^3_{5/8}`$ by Lemma <a href="#lem:E_N" data-reference-type="ref" data-reference="lem:E_N">6</a>(ii); note $`\mathcal Y_{\rm lo}=H^2_{1/4}\cap H^3_{5/8}`$), and $`\tilde f=N_{1/4}^{-1}F+\frac\pi2a\varphi_*=N_{5/8}^{-1}F+\frac\pi2a\psi_{5/8}`$.*

</div>

<div class="proof">

*Proof.* $`\widehat F/N`$ is meromorphic on $`\overline{\mathbb S}`$ with a single simple pole at $`m=\frac12`$ (Lemma <a href="#lem:E_N" data-reference-type="ref" data-reference="lem:E_N">6</a>(i)), with residue $`\widehat F(\frac12)/N'(\frac12)=\frac\pi2a(F)`$. Put $`\Phi:=\widehat F/N-\frac\pi2a(F)(m-\frac12)^{-1}`$; it is holomorphic on $`\mathbb S`$ and in $`L^2`$ on every line (as $`|m-\frac12|\ge\frac18`$). The inverse Mellin transforms of $`(m-\frac12)^{-1}`$ on $`\operatorname{Re}m=\frac14`$ and $`\frac58`$ are $`-e^{z/2}\mathbf 1_{z<0}`$ and $`e^{z/2}\mathbf 1_{z>0}`$. Lemma <a href="#lem:E_twoline" data-reference-type="ref" data-reference="lem:E_twoline">5</a>(ii) gives $`f_{1/4}+\frac\pi2a e^{z/2}\mathbf 1_{z<0}=f_{5/8}-\frac\pi2ae^{z/2}\mathbf 1_{z>0}`$, i.e. $`f_{1/4}=f_{5/8}-\frac\pi2ae^{z/2}`$, and $`\varphi_*-e^{z/2}=\psi_{5/8}`$. Here $`\psi_{5/8}\in H^j_{5/8}`$ for all $`j`$ ($`\psi_{5/8}\sim -e^{3z/2}`$ at $`-\infty`$, $`\sim -e^{z/2}`$ at $`+\infty`$) and $`\varphi_*\in H^j_{1/4}`$ for all $`j`$, but $`\varphi_*\notin L^2_{5/8}`$ ($`\varphi_*^2e^{-5z/4}\sim e^{-z/4}`$ as $`z\to-\infty`$); this is why the factor $`t^{-1/4}`$ appears in Lemma <a href="#lem:E_rk" data-reference-type="ref" data-reference="lem:E_rk">10</a>. ◻

</div>

<div id="lem:E_rk" class="lem">

**Lemma 10** (The correction $`h_{\rm rk}`$). *For $`\alpha\in L^\infty(0,T)`$, $`s\le T\le2`$ and $`j\le5`$:
``` math
\|h_{\rm rk}[\alpha](s)\|_{H^j_{1/4}}\le C\!\int_0^s\!|\alpha|\,ds',\qquad \|h_{\rm rk}[\alpha](s)\|_{H^j_{5/8}}\le C\!\int_0^s\!\bigl((s-s')^{-1/4}+1\bigr)|\alpha(s')|\,ds';
```
in particular $`\|h_{\rm rk}[\alpha](s)\|_{H^3_{1/4}\cap H^5_{5/8}}\le Cs^{3/4}\|\alpha\|_{L^\infty(0,s)}`$.*

</div>

<div class="proof">

*Proof.* It suffices to bound $`\Lambda_j(t):=\|e^{-ut}\varphi_*\|_{H^j_\sigma}`$, $`0\le t\le2`$. Since $`\partial_z^i e^{-ut}=P_i(tu)e^{-tu}`$ with $`P_i`$ a polynomial and $`\partial_z^i\varphi_*=O(\varphi_*)`$, and $`\varphi_*\le e^{-|z|/2}`$, one has $`|\partial_z^i(e^{-ut}\varphi_*)|\le C\min(e^{-|z|/2},\ldots)`$; for $`\sigma=\frac14`$ the weight $`e^{-\sigma z}\varphi_*\le e^{-|z|/4}`$ gives $`\Lambda_j\le C`$ uniformly in $`t`$. For $`\sigma=\frac58`$ the only delicate region is $`z\to-\infty`$, where $`e^{-5z/8}\varphi_*\approx e^{-z/8}`$ and, with $`u=e^{-z/2}`$, $`dz=-2du/u`$, $`\int_{z<0}e^{-5z/4}|\partial^i(e^{-ut}\varphi_*)|^2dz\le C\int_1^\infty u^{1/2}(tu)^{2i}e^{-2tu}\frac{du}u\le Ct^{-1/2}`$ (substitute $`y=tu`$); this gives $`\Lambda_j\le C(1+t^{-1/4})`$. Integrating against $`|\alpha|`$ and $`\int_0^s(s-s')^{-1/4}ds'=\frac43s^{3/4}`$ gives the claims. ◻

</div>

## Nonlinear bounds

<div id="lem:E_bounds" class="lem">

**Lemma 11** (Products and the nonlinear terms). *There is $`C`$ such that for real $`G,G'\in\mathcal G`$ ($`G=Nh`$, $`G'=Nh'`$, $`h,h'\in\mathcal Y`$, $`b=QG`$, $`b'`$ below denotes $`QG'`$):*

1.  *For $`0\le s\le\frac54`$, $`\sigma\in\{\frac14,\frac58\}`$ and $`\beta\in H^2(\mathbb R)`$: $`\|\beta F\|_{H^s_\sigma}\le C\|\beta\|_{H^2}\|F\|_{H^s_\sigma}`$; for $`\beta\in H^1(\mathbb R)`$ and $`0\le s\le\frac14`$ the same with $`\|\beta\|_{H^1}`$.*

2.  *$`\|b\|_{H^2}\le C\|G\|_{\mathcal G}\le C\|h\|_{\mathcal Y}`$ and $`\|\mathcal P(G)\|_{\mathcal J}\le C\|G\|_{\mathcal G}^2`$;*

3.  *$`|\mathcal B(G,G')|\le C\|G\|_{\mathcal J}\|G'\|_{\mathcal J}`$; in particular $`|\alpha(G)|\le C\|G\|_{\mathcal J}^2`$.*

4.  *(lower-order differences) for $`h_1,h_2\in\mathcal Y`$ with $`\|h_i\|_{\mathcal Y}\le M`$ and $`G_i=Nh_i`$, $`\delta G=G_1-G_2`$: $`\|\mathcal P(G_1)-\mathcal P(G_2)+b_1D\delta G\|_{H^0_{1/4}\cap H^{1/4}_{5/8}}\le CM\|\delta h\|_{\mathcal Y_{\rm lo}}`$ and $`|\alpha(G_1)-\alpha(G_2)|\le CM\|\delta h\|_{\mathcal Y_{\rm lo}}`$, where $`\delta h=h_1-h_2`$.*

</div>

<div class="proof">

*Proof.* (i) With $`F_\sigma=e^{-\sigma z}F`$, $`e^{-\sigma z}\beta F=\beta F_\sigma`$ and $`\widehat{\beta F_\sigma}=\frac1{2\pi}\widehat\beta*\widehat{F_\sigma}`$. By $`\langle\xi\rangle^s\le2^s(\langle\xi-\eta\rangle^s+\langle\eta\rangle^s)`$ and Young ($`L^1*L^2\subset L^2`$), $`\|\beta F_\sigma\|_{H^s}\le C(\|\widehat\beta\|_{L^1}+\|\langle\eta\rangle^s\widehat\beta\|_{L^1})\|F_\sigma\|_{H^s}`$, and $`\|\langle\eta\rangle^s\widehat\beta\|_{L^1}\le(\int\langle\eta\rangle^{2s-2t})^{1/2}\|\beta\|_{H^t}`$, finite for $`t=2`$, $`s\le\frac54`$ and for $`t=1`$, $`s\le\frac14`$. (ii) The first bound is Lemma <a href="#lem:E_Q" data-reference-type="ref" data-reference="lem:E_Q">7</a>(ii) together with $`\|G\|_{H^1_{1/4}}\le C\|h\|_{H^3_{1/4}}`$, $`\|G\|_{H^1_{5/8}}\le C\|h\|_{H^4_{5/8}}`$. For the second, $`\|bDG\|_{L^2_\sigma}\le\|b\|_{L^\infty}\|DG\|_{L^2_\sigma}`$ and $`\|bG\|_{L^2_\sigma}\le\|b\|_{L^\infty}\|G\|_{L^2_\sigma}`$. (iii) Split $`\int=\int_{z\ge0}+\int_{z\le0}`$ in <a href="#eq:E_alpha" data-reference-type="eqref" data-reference="eq:E_alpha">[eq:E_alpha]</a> and use Cauchy–Schwarz in the form $`e^{-z/2}|b'G|=(e^{-z/4}|b'|)(e^{-z/4}|G|)`$ on $`z\ge0`$ and $`(e^{z/8}|b'|)(e^{-5z/8}|G|)`$ on $`z\le0`$: $`|\mathcal B(G,G')|\le\frac1\pi\bigl(\|e^{z/4}b'\|_{L^2}\|G'\|_{L^2_{1/4}}+\|e^{-z/8}b'\|_{L^2}\|G'\|_{L^2_{5/8}}\bigr)`$ (using $`e^{-z/4}\le e^{z/4}`$ for $`z\ge0`$ and $`e^{z/8}\le e^{-z/8}`$ for $`z\le0`$), which is $`\le C\|G\|_{\mathcal J}\|G'\|_{\mathcal J}`$ by Lemma <a href="#lem:E_Q" data-reference-type="ref" data-reference="lem:E_Q">7</a>(iii). (The boundary terms in the integration by parts leading to <a href="#eq:E_alpha" data-reference-type="eqref" data-reference="eq:E_alpha">[eq:E_alpha]</a> vanish for $`G\in\mathcal G`$, and the resulting bilinear form is continuous on $`\mathcal J\times\mathcal J`$, which gives the formula by density when needed.) (iv) $`\mathcal P(G_1)-\mathcal P(G_2)=-b_1D\delta G-\delta b\,DG_2+\frac12b_1\delta G+\frac12\delta b\,G_2`$ with $`\delta b=Q\delta G`$ and $`a(\delta G)=0`$. By Lemma <a href="#lem:E_Q" data-reference-type="ref" data-reference="lem:E_Q">7</a>(ii) with $`t=1`$, $`\|\delta b\|_{H^1}\le C\|\delta G\|_{\mathcal J}\le C\|\delta h\|_{\mathcal Y_{\rm lo}}`$. Then $`\|\delta b\,DG_2\|_{L^2_{1/4}}\le\|\delta b\|_\infty\|G_2\|_{H^1_{1/4}}`$, $`\|\delta b\,DG_2\|_{H^{1/4}_{5/8}}\le C\|\delta b\|_{H^1}\|G_2\|_{H^{5/4}_{5/8}}`$ by (i); similarly for $`b_1\delta G`$ ($`\|\delta G\|_{H^{1/4}_{5/8}}\le C\|\delta h\|_{\mathcal Y_{\rm lo}}`$) and $`\delta b\,G_2`$. The $`\alpha`$ difference is $`\mathcal B(G_1,G_1)-\mathcal B(G_2,G_2)=\mathcal B(\delta G,G_1)+\mathcal B(G_2,\delta G)`$, bounded by (iii). ◻

</div>

<div id="lem:E_volterra" class="lem">

**Lemma 12** (Volterra closure for $`\alpha`$). *There are $`R_0,C>0`$ such that if $`\tilde h\in C([0,2];\mathcal Y)`$, $`\sup\|\tilde h\|_{\mathcal Y}\le R\le R_0`$, then there is a unique $`\alpha=\alpha[\tilde h]\in L^\infty(0,2)`$, $`\|\alpha\|_\infty\le CR^2`$, with $`\alpha(s)=\alpha(N(\tilde h(s)+h_{\rm rk}[\alpha](s)))`$; and for two such $`\tilde h_1,\tilde h_2`$: $`\|\alpha[\tilde h_1]-\alpha[\tilde h_2]\|_{L^\infty(0,s)}\le CR\sup_{s'\le s}\|\tilde h_1(s')-\tilde h_2(s')\|_{\mathcal Y_{\rm lo}}`$.*

</div>

<div class="proof">

*Proof.* For fixed $`s`$, $`h_{\rm rk}[\alpha](s)`$ depends only on $`\alpha|_{[0,s)}`$ (Lemma <a href="#lem:E_rk" data-reference-type="ref" data-reference="lem:E_rk">10</a>), so this is a Volterra equation of the second kind with a quadratic nonlinearity. By Lemma <a href="#lem:E_bounds" data-reference-type="ref" data-reference="lem:E_bounds">11</a>(iii) and Lemma <a href="#lem:E_rk" data-reference-type="ref" data-reference="lem:E_rk">10</a>, the map $`\Xi:\alpha\mapsto\alpha(N(\tilde h+h_{\rm rk}[\alpha]))`$ satisfies $`\|\Xi(\alpha)\|_\infty\le C(R+C\|\alpha\|_\infty)^2`$ and $`|\Xi(\alpha_1)-\Xi(\alpha_2)|(s)\le CR'\,\|h_{\rm rk}[\alpha_1-\alpha_2](s)\|_{\mathcal Y_{\rm lo}}\le CR'\,s^{3/4}\|\alpha_1-\alpha_2\|_{L^\infty(0,s)}`$, with $`R'=R+C\|\alpha\|_\infty`$. On the ball $`\|\alpha\|_\infty\le2CR^2`$ this is a contraction on $`L^\infty(0,2)`$ once $`R_0`$ is small. The Lipschitz dependence on $`\tilde h`$ is the same estimate with Lemma <a href="#lem:E_bounds" data-reference-type="ref" data-reference="lem:E_bounds">11</a>(iii) and Gronwall in $`s`$. ◻

</div>

## Two structural estimates

<div id="lem:E_diss" class="lem">

**Lemma 13** (Exact hierarchical $`u`$-dissipation). *Let $`k\in\{2,3,4\}`$, $`u=e^{-z/2}`$, and let $`v\in C_c^\infty(\mathbb R)`$ be real (the identities extend by density to all $`v`$ with $`v\in H^k`$, $`u^{1/2}v\in H^k`$). Put $`A_i:=\int u|\partial^iv|^2dz`$. Then for $`0\le m\le4`$
``` math
\begin{equation}
\label{eq:E_kappa}
\int\partial^m(uv)\,\partial^mv\,dz=\sum_{i=0}^m\kappa_{m,i}A_i,\qquad
\begin{array}{c|ccccc}
 & i=0&1&2&3&4\\\hline
m=0&1&&&&\\
m=1&-\frac18&1&&&\\
m=2&\frac1{32}&-\frac12&1&&\\
m=3&-\frac1{128}&\frac3{16}&-\frac98&1&\\
m=4&\frac1{512}&-\frac1{16}&\frac58&-2&1
\end{array}
\end{equation}
```
Consequently, for the hierarchical weights $`c^{(k)}`$ one has $`\sum_{m\le k}c^{(k)}_m\int\partial^m(uv)\partial^mv=\sum_{i\le k}\theta^{(k)}_ic^{(k)}_iA_i`$ with
``` math
\theta^{(2)}=\bigl(\tfrac{497}{512},\tfrac78,1\bigr),\quad
\theta^{(3)}=\bigl(\tfrac{7951}{8192},\tfrac{227}{256},\tfrac{23}{32},1\bigr),\quad
\theta^{(4)}=\bigl(\tfrac{650281}{663552},\tfrac{3185}{3456},\tfrac{239}{288},\tfrac23,1\bigr),
```
all $`\ge\frac23`$; hence $`\operatorname{Re}\langle uf,f\rangle_{H^k_{\sigma;\mathrm h}}\ge\frac23\mathsf D_{k,\sigma}(f)`$ in the sense of the bilinear form $`\mathfrak a_0`$ below.*

</div>

<div class="proof">

*Proof.* Since $`u'=-u/2`$, $`\partial^m(uv)=u\sum_{j\le m}\binom mj(-\tfrac12)^j\partial^{m-j}v`$, so it suffices to know $`R_{a,b}:=\int u\,\partial^av\,\partial^bv`$ in terms of the $`A_i`$. For $`a=b`$ it is $`A_a`$; for $`b=a+1`$, $`R_{a,a+1}=\frac12\int u\,\partial(|\partial^av|^2)=\frac14A_a`$; for $`b\ge a+2`$ one integration by parts gives $`R_{a,b}=-\int(u\partial^av)'\partial^{b-1}v=\frac12R_{a,b-1}-R_{a+1,b-1}`$. Iterating produces the table <a href="#eq:E_kappa" data-reference-type="eqref" data-reference="eq:E_kappa">[eq:E_kappa]</a> (a finite rational computation, reproducible from the three rules above). Summing with the weights $`c^{(k)}_m`$ ($`c^{(2)}=(16,4,1)`$, $`c^{(3)}=(64,16,4,1)`$, $`c^{(4)}=(1296,216,36,6,1)`$) gives the $`\theta^{(k)}_i`$. ◻

</div>

<div id="lem:E_TC" class="lem">

**Lemma 14** (Transport commutator). *Let $`(\sigma,k)\in\{(\frac14,2),(\frac14,3),(\frac58,3),(\frac58,4)\}`$, $`\gamma:=k-p_\sigma\in\{0,1,\frac14,\frac54\}`$, let $`\beta\in H^2(\mathbb R)`$ be real, and for $`h\in H^{k+1}_\sigma`$ set $`T_\beta h:=N_\sigma^{-1}\bigl(\beta\,D(N_\sigma h)\bigr)`$. Then
``` math
\bigl|\operatorname{Re}\langle T_\beta h,h\rangle_{H^k_{\sigma;\mathrm h}}\bigr|\le C\|\beta\|_{H^2}\|h\|^2_{H^k_{\sigma;\mathrm h}} .
```*

</div>

<div class="proof">

*Proof.* Write $`m=\sigma+i\xi`$, $`W=W_k`$, $`N(\sigma+i\xi)=A(\xi)e^{i\Phi(\xi)}`$ with $`A=A_\sigma`$, and $`\psi(\xi):=W(\xi)\widehat h(\sigma+i\xi)`$, so $`\|h\|^2_{H^k_{\sigma;\mathrm h}}=\frac1{2\pi}\|\psi\|_{L^2}^2`$. With $`\widehat\beta_0(\eta)=\int e^{-i\eta z}\beta\,dz`$ and $`\widehat{\beta F}(\sigma+i\xi)=\frac1{2\pi}\int\widehat\beta_0(\eta)\widehat F(\sigma+i(\xi-\eta))d\eta`$,
``` math
\begin{gather*}
\langle T_\beta h,h\rangle_{H^k_{\sigma;\mathrm h}}=\frac1{(2\pi)^2}\iint\widehat\beta_0(\eta)\,K(\xi,\xi')\,\psi(\xi')\overline{\psi(\xi)}\,d\eta\,d\xi,\qquad\xi'=\xi-\eta,\\
K(\xi,\xi')=(\sigma+i\xi')\,\rho(\xi,\xi')\,e^{i(\Phi(\xi')-\Phi(\xi))},
\end{gather*}
```
where $`\rho(\xi,\xi')=A_k(\xi')/A_k(\xi)`$ and $`A_k:=A/W`$. As $`\beta`$ is real, $`\widehat\beta_0(-\eta)=\overline{\widehat\beta_0(\eta)}`$, and exchanging the names of $`\xi,\xi'`$ in the complex conjugate gives
``` math
\operatorname{Re}\langle T_\beta h,h\rangle=\frac1{2(2\pi)^2}\iint\widehat\beta_0(\eta)\,e^{i(\Phi(\xi')-\Phi(\xi))}\Bigl[\sigma(\rho+\rho^{-1})+i(\rho\,\xi'-\rho^{-1}\xi)\Bigr]\psi(\xi')\overline{\psi(\xi)}\,d\eta\,d\xi ,
```
so the oscillatory phase factors out with modulus one (this is the *exact phase cancellation*; it is the only place where the structure $`N=Ae^{i\Phi}`$ enters, and no information on $`\Phi`$ is needed). It remains to bound the bracket, $`|[\cdot]|\le C\langle\eta\rangle^{\max(1,\gamma)}`$. By Lemma <a href="#lem:E_N" data-reference-type="ref" data-reference="lem:E_N">6</a>(ii),(iii) and $`W\asymp\langle\xi\rangle^k`$, $`|\partial_\xi\ln W|\le C\langle\xi\rangle^{-1}`$, one has $`A_k\asymp\langle\xi\rangle^{-\gamma}`$ and $`|\partial_\xi\ln A_k|\le C\langle\xi\rangle^{-1}`$. *Case $`|\eta|\le\frac12|\xi|`$.* By the mean value theorem $`|\ln\rho|\le C|\eta|/\langle\xi\rangle\le C`$, hence $`\rho^{\pm1}\le C`$ and $`|\rho-\rho^{-1}|\le C|\eta|/\langle\xi\rangle`$; then $`|\rho\xi'-\rho^{-1}\xi|=|(\rho-\rho^{-1})\xi-\rho\eta|\le C|\eta|`$. *Case $`|\eta|>\frac12|\xi|`$.* Then $`\langle\xi\rangle,\langle\xi'\rangle\le C\langle\eta\rangle`$ and $`\rho\asymp(\langle\xi\rangle/\langle\xi'\rangle)^{\gamma}`$, so $`\rho^{\pm1}\le C\langle\eta\rangle^{\gamma}`$, $`|\rho\xi'|\le C\langle\xi'\rangle^{1-\gamma}\langle\xi\rangle^{\gamma}`$, $`|\rho^{-1}\xi|\le C\langle\xi\rangle^{1-\gamma}\langle\xi'\rangle^{\gamma}`$, each $`\le C\langle\eta\rangle^{\max(1,\gamma)}`$ (if $`1-\gamma<0`$ drop the negative power). Since $`\max(1,\gamma)\le\frac54`$, $`\int\langle\eta\rangle^{5/4}|\widehat\beta_0|d\eta\le(\int\langle\eta\rangle^{-3/2})^{1/2}\|\beta\|_{H^2}`$, and Young’s inequality ($`L^1*L^2`$) in the double integral gives the claim; for $`h\in H^{k+1}_\sigma`$ every integral converges absolutely. ◻

</div>

#### Remark (numerical sanity check of the kernel).

The bound $`|[\cdot]|\le C\langle\eta\rangle^{\max(1,\gamma)}`$ was also evaluated on a logarithmic grid $`10^{-3}\le|\xi|,|\eta|\le10^4`$ for the four pairs $`(\sigma,k)`$, using a stable evaluation of $`\ln|\cos(\pi(\sigma+i\xi))|`$ and $`\operatorname{Re}\ln\Gamma`$; the maximum of $`|[\cdot]|/\langle\eta\rangle^{\max(1,\gamma)}`$ was about $`8.5,\,28,\,21,\,36`$ for $`(\frac14,3),(\frac58,4),(\frac14,2),(\frac58,3)`$, i.e. bounded as the lemma asserts. This is a consistency check, not part of the proof.

## The viscous problem and the energy estimate

Let $`L:=-(\partial_z-\frac14)(\partial_z-\frac58)+\frac14`$, a Mellin multiplier commuting with $`N`$, with $`\widehat L(\sigma+i\xi)=\xi^2+\frac14\pm\frac{3}{8}i\xi`$ for $`\sigma=\frac14`$, $`\frac58`$ respectively; thus $`\operatorname{Re}\widehat L=\xi^2+\frac14`$ on both lines. For $`\delta\in(0,1]`$ consider the *viscous problem*
``` math
\begin{equation}
\label{eq:E_visc}
h_s+uh+\delta Lh=N_{1/4}^{-1}\mathcal P(Nh),\qquad h(0)=\varepsilon h_0 .
\end{equation}
```
Using Lemma <a href="#lem:E_shift" data-reference-type="ref" data-reference="lem:E_shift">9</a> and <a href="#eq:E_rk" data-reference-type="eqref" data-reference="eq:E_rk">[eq:E_rk]</a>, $`\tilde h=h-h_{\rm rk}[\alpha]`$, $`\alpha=\alpha(Nh)`$, satisfies
``` math
\begin{equation}
\label{eq:E_htilde}
\tilde h_s+u\tilde h+\delta L\tilde h=\tilde f[h]-\delta Lh_{\rm rk}[\alpha],\qquad \tilde f[h]:=N_{1/4}^{-1}\mathcal P(Nh)+\tfrac\pi2\alpha\varphi_*=N_{5/8}^{-1}\mathcal P(Nh)+\tfrac\pi2\alpha\psi_{5/8}\in\mathcal Y_{\rm lo},
\end{equation}
```
with $`\mathcal P(Nh)=-bD(N\tilde h)-bD(Nh_{\rm rk})+\frac12bNh`$. This is the identity used in energy estimates: on the line $`\sigma=\frac14`$ the first expression of $`\tilde f`$ is used, on $`\sigma=\frac58`$ the second. Put $`H:=\mathcal Y`$, $`V:=\{f\in H^4_{1/4}\cap H^5_{5/8}:\ u^{1/2}f\in\mathcal Y\}`$ with $`\|f\|_V^2:=\|f\|^2_{H^4_{1/4}}+\|f\|^2_{H^5_{5/8}}+\mathsf D(f)`$, and the bilinear forms (with $`v_f=e^{-\sigma z}f`$, $`L_\sigma=e^{-\sigma z}Le^{\sigma z}`$)
``` math
\mathfrak a_\delta(f,g):=\sum_{(k,\sigma)\in\{(3,\frac14),(4,\frac58)\}}\sum_{m\le k}c^{(k)}_m\Bigl[\int\partial^m(uv_f)\partial^mv_g+\delta\int\partial^m(L_\sigma v_f)\partial^mv_g\Bigr],
```
so that $`\mathfrak a_\delta(f,g)=\langle uf,g\rangle_{\mathcal Y}+\delta\langle Lf,g\rangle_{\mathcal Y}`$ whenever these are defined. Expanding $`\partial^m(uv)`$ as in Lemma <a href="#lem:E_diss" data-reference-type="ref" data-reference="lem:E_diss">13</a> and using Cauchy–Schwarz, $`\mathfrak a_\delta`$ is bounded on $`V\times V`$. By Lemma <a href="#lem:E_diss" data-reference-type="ref" data-reference="lem:E_diss">13</a>, $`\operatorname{Re}\mathfrak a_\delta(f,f)\ge\frac23\mathsf D(f)+\delta c_*(\|f\|^2_{H^4_{1/4}}+\|f\|^2_{H^5_{5/8}})\ge c_\delta\|f\|_V^2`$ for $`f\in V`$ (here $`W_k^2(\xi)(\xi^2+\frac14)\ge c\langle\xi\rangle^{2k+2}`$). $`V`$ is a Hilbert space, continuously and densely embedded in $`H`$ ($`C_c^\infty\subset V`$), so $`V\subset H\subset V^*`$ is a Gelfand triple. Moreover, for $`f\in\mathcal Y_{\rm lo}`$ and $`g\in V`$, $`|\langle f,g\rangle_{\mathcal Y}|\le C\|f\|_{\mathcal Y_{\rm lo}}\|g\|_{H^4_{1/4}\cap H^5_{5/8}}`$ (move one derivative in each hierarchical term), so $`\mathcal Y_{\rm lo}\subset V^*`$.

<div id="prop:E_apriori" class="prop">

**Proposition 2** (A priori estimate). *There are $`\varepsilon_1,C_2>0`$ (independent of $`\delta\in(0,1]`$) such that if $`h`$ solves <a href="#eq:E_visc" data-reference-type="eqref" data-reference="eq:E_visc">[eq:E_visc]</a> on $`[0,T]`$, $`T\le2`$, with $`\tilde h\in C([0,T];\mathcal Y)\cap L^2(0,T;V)`$ and $`\|h_0\|_{\mathcal Y}\le1`$, $`\varepsilon\le\varepsilon_1`$, and $`E(s):=\|\tilde h(s)\|^2_{\mathcal Y}\le4\varepsilon^2`$ on $`[0,T]`$, then in fact $`E(s)\le\frac32\varepsilon^2`$, $`\|h_{\rm rk}[\alpha](s)\|_{H^5_{5/8}}\le C_2\varepsilon^2s^{3/4}`$, $`\|h(s)\|_{\mathcal Y}\le3\varepsilon`$, and $`\int_0^T\mathsf D(\tilde h)\,ds+\delta\int_0^T(\|\tilde h\|^2_{H^4_{1/4}}+\|\tilde h\|^2_{H^5_{5/8}})ds\le C_2\varepsilon^2`$.*

</div>

<div class="proof">

*Proof.* By the Lions–Magenes lemma \[?, Ch. III, Lemma 1.2\] in the triple $`V\subset H\subset V^*`$, $`E`$ is absolutely continuous and $`\frac12E'=-\operatorname{Re}\mathfrak a_\delta(\tilde h,\tilde h)+\operatorname{Re}\langle\tilde f[h],\tilde h\rangle_{\mathcal Y}-\delta\langle Lh_{\rm rk},\tilde h\rangle_{\mathcal Y}`$. Under $`E\le4\varepsilon^2`$ (the bounds on $`\alpha`$ and $`h_{\rm rk}`$ below follow by a continuity argument: let $`|\alpha|\le C_2\|h\|_{\mathcal Y}^2`$ and $`M:=18C_2`$; if $`|\alpha|\le M\varepsilon^2`$ on $`[0,s]`$, then $`\|h_{\rm rk}\|\le C\varepsilon^2`$ and $`\|h\|_{\mathcal Y}\le3\varepsilon`$ for $`\varepsilon`$ small, hence $`|\alpha|\le9C_2\varepsilon^2=\frac12M\varepsilon^2`$ on $`[0,s]`$; $`\alpha`$ is continuous in $`s`$, because $`\tilde h\in C([0,T];\mathcal Y)`$ by hypothesis and $`h_{\rm rk}[\alpha]`$ is continuous in $`s`$ for $`\alpha\in L^\infty`$ by Lemma <a href="#lem:E_rk" data-reference-type="ref" data-reference="lem:E_rk">10</a>, so $`h`$ and $`G=Nh`$ are continuous with values in $`\mathcal Y`$ and $`\mathcal J`$ respectively; and $`|\alpha(0)|\le C_2\varepsilon^2`$ since $`h(0)=\varepsilon h_0`$ and $`h_{\rm rk}(0)=0`$. The set of such $`s`$ is therefore open and closed in $`[0,T]`$, hence all of it)), Lemma <a href="#lem:E_rk" data-reference-type="ref" data-reference="lem:E_rk">10</a> and Lemma <a href="#lem:E_bounds" data-reference-type="ref" data-reference="lem:E_bounds">11</a>(ii),(iii) give $`\|h_{\rm rk}\|_{H^3_{1/4}\cap H^5_{5/8}}\le C\varepsilon^2`$ (using $`|\alpha|\le C\|h\|_{\mathcal Y}^2`$ and $`\|h\|_{\mathcal Y}\le2\varepsilon+C\varepsilon^2`$), $`\|b\|_{H^2}\le C\varepsilon`$, $`|\alpha|\le C\varepsilon^2`$. Expand $`\tilde f`$ using the representation of <a href="#eq:E_htilde" data-reference-type="eqref" data-reference="eq:E_htilde">[eq:E_htilde]</a> on each line:

- the term $`-N_\sigma^{-1}(bD(N\tilde h))=-T_b\tilde h`$ contributes at most $`C\|b\|_{H^2}E\le C\varepsilon E`$ by Lemma <a href="#lem:E_TC" data-reference-type="ref" data-reference="lem:E_TC">14</a> (here $`\tilde h\in V\subset H^{k+1}_\sigma`$ is used);

- $`\|N_\sigma^{-1}(bD(Nh_{\rm rk}))\|_{H^{k}_\sigma}\le C\|bD(Nh_{\rm rk})\|_{H^{k-p_\sigma}_\sigma}\le C\|b\|_{H^2}\|h_{\rm rk}\|_{H^{k+1}_\sigma}\le C\varepsilon^3`$ by Lemma <a href="#lem:E_bounds" data-reference-type="ref" data-reference="lem:E_bounds">11</a>(i) (the products involve $`k-p_\sigma\le\frac54`$), so this term contributes $`\le C\varepsilon^3\sqrt E`$;

- $`\|N_\sigma^{-1}(bNh)\|_{H^k_\sigma}\le C\|b\|_{H^2}\|Nh\|_{H^{k-p_\sigma}_\sigma}\le C\varepsilon\|h\|_{H^k_\sigma}`$, contributing $`\le C\varepsilon(\sqrt E+\varepsilon^2)\sqrt E`$;

- $`\frac\pi2|\alpha|\,|\langle\varphi_*,\tilde h\rangle_{H^3_{1/4;\rm h}}|`$ and the same with $`\psi_{5/8}`$ at $`\sigma=\frac58`$: $`\le C\varepsilon^2\sqrt E`$ since $`\varphi_*\in H^\infty_{1/4}`$ and $`\psi_{5/8}\in H^\infty_{5/8}`$ (Lemma <a href="#lem:E_shift" data-reference-type="ref" data-reference="lem:E_shift">9</a>), which are the weights in which each pairing is taken;

- $`\delta|\langle Lh_{\rm rk},\tilde h\rangle_{\mathcal Y}|\le\frac{\delta c_*}2(\|\tilde h\|^2_{H^4_{1/4}}+\|\tilde h\|^2_{H^5_{5/8}})+C\delta\|h_{\rm rk}\|^2_{H^4_{1/4}\cap H^5_{5/8}}`$, absorbed on the left (cost $`C\varepsilon^4`$).

Since $`\sqrt E\le2\varepsilon`$, we get $`E'+\frac43\mathsf D(\tilde h)+\delta c_*(\cdots)\le C\varepsilon E+C\varepsilon^3`$, so $`E(s)\le(E(0)+C\varepsilon^3s)e^{C\varepsilon s}`$ with $`E(0)=\varepsilon^2\|h_0\|^2_{\mathcal Y}\le\varepsilon^2`$, whence $`E\le\frac32\varepsilon^2`$ for $`\varepsilon\le\varepsilon_1`$; the dissipation bound follows by integrating, and the other claims from Lemma <a href="#lem:E_rk" data-reference-type="ref" data-reference="lem:E_rk">10</a>. ◻

</div>

<div id="prop:E_viscous" class="prop">

**Proposition 3** (Viscous solutions). *For $`\delta\in(0,1]`$ and $`\varepsilon\le\varepsilon_1`$ there is a solution $`h^\delta`$ of <a href="#eq:E_visc" data-reference-type="eqref" data-reference="eq:E_visc">[eq:E_visc]</a> on $`[0,2]`$ with $`\tilde h^\delta\in C([0,2];\mathcal Y)\cap L^2(0,2;V)`$, satisfying the conclusions of Proposition <a href="#prop:E_apriori" data-reference-type="ref" data-reference="prop:E_apriori">2</a>.*

</div>

<div class="proof">

*Proof.* *Linear theory.* By the coercivity and boundedness of $`\mathfrak a_\delta`$ on $`V`$ and Lions’ theorem \[?, Ch. 3, §4\] (see also \[?, Ch. XVIII, §3\]), for every $`w_0\in H`$ and $`\mathfrak f\in L^2(0,T;V^*)`$ there is a unique $`w\in W(0,T):=L^2(0,T;V)\cap C([0,T];H)`$ with $`w'\in L^2(0,T;V^*)`$, $`w'+\mathfrak A_\delta w=\mathfrak f`$ in $`V^*`$ ($`\langle\mathfrak A_\delta f,g\rangle=\mathfrak a_\delta(f,g)`$), $`w(0)=w_0`$, and $`\|w\|_{C(H)}^2+c_\delta\|w\|_{L^2(V)}^2\le\|w_0\|_H^2+c_\delta^{-1}\|\mathfrak f\|_{L^2(V^*)}^2`$. *Fixed point.* Let $`B_R:=\{\tilde h\in C([0,T_1];H):\ \|\tilde h\|\le R\}`$, $`R=2\varepsilon`$. For $`\tilde h\in B_R`$ let $`\alpha=\alpha[\tilde h]`$ (Lemma <a href="#lem:E_volterra" data-reference-type="ref" data-reference="lem:E_volterra">12</a>), $`h=\tilde h+h_{\rm rk}[\alpha]`$ and $`\mathfrak f[\tilde h]:=\tilde f[h]-\delta Lh_{\rm rk}[\alpha]\in L^\infty(0,T_1;\mathcal Y_{\rm lo})\subset L^2(0,T_1;V^*)`$. By Lemmas <a href="#lem:E_bounds" data-reference-type="ref" data-reference="lem:E_bounds">11</a>, <a href="#lem:E_rk" data-reference-type="ref" data-reference="lem:E_rk">10</a>, <a href="#lem:E_volterra" data-reference-type="ref" data-reference="lem:E_volterra">12</a> (the transport term loses one derivative but is measured in $`\mathcal Y_{\rm lo}`$, where $`\|N^{-1}(bD\,\delta G)\|_{\mathcal Y_{\rm lo}}\le C\|b\|_{H^2}\|\delta h\|_{\mathcal Y}`$), $`\|\mathfrak f[\tilde h]\|_{\mathcal Y_{\rm lo}}\le CR^2`$ and $`\|\mathfrak f[\tilde h_1]-\mathfrak f[\tilde h_2]\|_{\mathcal Y_{\rm lo}}\le CR\|\tilde h_1-\tilde h_2\|_{C(H)}`$ (the $`\delta Lh_{\rm rk}`$ part is smaller by a factor $`\delta`$). Let $`\Gamma(\tilde h)`$ be the solution $`w`$ of the linear problem with $`\mathfrak f=\mathfrak f[\tilde h]`$, $`w_0=\varepsilon h_0`$. The linear estimate gives $`\|\Gamma\tilde h\|_{C(H)}\le\varepsilon+C_\delta T_1^{1/2}R^2`$ and $`\|\Gamma\tilde h_1-\Gamma\tilde h_2\|_{C(H)}\le C_\delta T_1^{1/2}R\|\tilde h_1-\tilde h_2\|_{C(H)}`$, so $`\Gamma`$ is a contraction of $`B_R`$ for $`T_1=T_1(\delta,\varepsilon)>0`$ small. The fixed point is the (unique) solution of <a href="#eq:E_htilde" data-reference-type="eqref" data-reference="eq:E_htilde">[eq:E_htilde]</a>. *Continuation.* By Proposition <a href="#prop:E_apriori" data-reference-type="ref" data-reference="prop:E_apriori">2</a>, as long as $`E\le4\varepsilon^2`$ one has $`E\le\frac32\varepsilon^2`$; $`T_1`$ depends only on $`\delta`$ and on the bound $`4\varepsilon^2`$ of $`E`$ at the restart time (the already constructed history of $`\alpha`$ enters only through the known function $`h_{\rm rk}`$, and all estimates above hold with an additional known contribution to $`h_{\rm rk}`$ obeying Lemma <a href="#lem:E_rk" data-reference-type="ref" data-reference="lem:E_rk">10</a>), hence the solution continues to $`T=2`$. ◻

</div>

## Vanishing viscosity and uniqueness

Let $`V_*:=\{f\in\mathcal Y:\ u^{1/2}f\in\mathcal Y_{\rm lo}\}`$ with $`\|f\|^2_{V_*}=\|f\|^2_{\mathcal Y}+\mathsf D_{\rm lo}(f)`$; $`V_*\subset\mathcal Y_{\rm lo}\subset V_*^*`$ is a Gelfand triple ($`\mathcal Y_{\rm lo}`$ carries its hierarchical inner product $`\langle\cdot,\cdot\rangle_{\rm lo}`$).

<div id="prop:E_lower" class="prop">

**Proposition 4** (Lower-norm estimate). *Let $`\delta_1,\delta_2\in[0,1]`$ and let, for $`i=1,2`$, $`h_i\in L^\infty(0,T;\mathcal Y)`$, $`\|h_i\|_{L^\infty\mathcal Y}\le M`$, solve the equation <a href="#eq:E_visc" data-reference-type="eqref" data-reference="eq:E_visc">[eq:E_visc]</a> with $`\delta_i`$ (for $`\delta_i=0`$ in the sense of Definition <a href="#def:E_solution" data-reference-type="ref" data-reference="def:E_solution">1</a>, including finite dissipation; for $`\delta_i>0`$ in the sense of Proposition <a href="#prop:E_viscous" data-reference-type="ref" data-reference="prop:E_viscous">3</a>), with the same initial datum $`h_i(0)=h_0'\in\mathcal Y`$. Then $`\sup_{s\le T}\|h_1-h_2\|^2_{\mathcal Y_{\rm lo}}\le C(M)(\delta_1+\delta_2)M^2`$. In particular (take $`\delta_1=\delta_2=0`$) $`h_1=h_2`$.*

</div>

<div class="proof">

*Proof.* Put $`w:=h_1-h_2`$, $`\Delta\alpha:=\alpha_1-\alpha_2`$, $`\tilde w:=\tilde h_1-\tilde h_2=w-h_{\rm rk}[\Delta\alpha]`$, and $`y(s):=\sup_{s'\le s}\|\tilde w(s')\|_{\mathcal Y_{\rm lo}}`$. *Equation for $`\tilde w`$.* From <a href="#eq:E_htilde" data-reference-type="eqref" data-reference="eq:E_htilde">[eq:E_htilde]</a>, $`\tilde w_s+u\tilde w+\delta_1L\tilde w=\Delta\tilde f-(\delta_1-\delta_2)L\tilde h_2-\delta_1Lh_{\rm rk}[\Delta\alpha]-(\delta_1-\delta_2)Lh_{\rm rk}[\alpha_2]`$ with $`\Delta\tilde f=\tilde f[h_1]-\tilde f[h_2]`$. It holds in $`\mathcal D'`$, and $`\tilde w\in L^2(0,T;V_*)`$ by finite dissipation. We claim $`\tilde w'\in L^2(0,T;V_*^*)`$: for $`g\in C_c^\infty`$, $`\langle f,g\rangle_{\rm lo}=\int f\,\vartheta_g\,dz`$ with $`\vartheta_g=\sum_\sigma e^{-\sigma z}\sum_m(-1)^mc_m\partial^{2m}(e^{-\sigma z}g)\in C_c^\infty`$, so the distributional equation tested with $`\vartheta_g`$ gives $`\frac d{ds}\langle\tilde w,g\rangle_{\rm lo}=-\langle u\tilde w,g\rangle_{\rm lo}+\dots`$, each term being bounded by $`C(\ldots)\|g\|_{V_*}`$ with $`(\ldots)\in L^2(0,T)`$ ($`|\langle u\tilde w,g\rangle_{\rm lo}|\le C\mathsf D_{\rm lo}(\tilde w)^{1/2}\mathsf D_{\rm lo}(g)^{1/2}`$; the remaining terms are bounded in $`\mathcal Y_{\rm lo}`$ resp. $`\mathcal Y`$-norms, see below); $`C_c^\infty`$ is dense in $`V_*`$. The Lions–Magenes lemma then gives $`\tilde w\in C([0,T];\mathcal Y_{\rm lo})`$ and
``` math
\tfrac12\tfrac d{ds}\|\tilde w\|^2_{\rm lo}=-\operatorname{Re}\langle u\tilde w,\tilde w\rangle_{\rm lo}-\delta_1\operatorname{Re}\langle L\tilde w,\tilde w\rangle_{\rm lo}+\operatorname{Re}\langle\Delta\tilde f,\tilde w\rangle_{\rm lo}-(\delta_1-\delta_2)\langle L\tilde h_2,\tilde w\rangle_{\rm lo}-\ldots
```
The first two terms are $`\le0`$ (Lemma <a href="#lem:E_diss" data-reference-type="ref" data-reference="lem:E_diss">13</a> with $`k\in\{2,3\}`$, and $`\operatorname{Re}\widehat L>0`$). *Estimate of $`\Delta\tilde f`$.* On each line write $`\mathcal P(G_1)-\mathcal P(G_2)=-b_1DN\tilde w-b_1DN(\delta h_{\rm rk})+\mathcal R`$, $`\delta h_{\rm rk}:=h_{\rm rk}[\Delta\alpha]`$, with $`\mathcal R`$ as in Lemma <a href="#lem:E_bounds" data-reference-type="ref" data-reference="lem:E_bounds">11</a>(iv). By Lemma <a href="#lem:E_TC" data-reference-type="ref" data-reference="lem:E_TC">14</a> (with $`(\sigma,k)=(\frac14,2),(\frac58,3)`$; $`\tilde w\in\mathcal Y=H^{k+1}_\sigma`$-level), the first term contributes $`\le C\|b_1\|_{H^2}\|\tilde w\|_{\rm lo}^2\le CM\|\tilde w\|^2_{\rm lo}`$; the second $`\le CM\|\delta h_{\rm rk}\|_{H^3_{1/4}\cap H^4_{5/8}}\|\tilde w\|_{\rm lo}`$; the third and the $`\Delta\alpha`$-terms are $`\le CM(\|\tilde w\|_{\rm lo}+\|\delta h_{\rm rk}\|_{\mathcal Y_{\rm lo}})\|\tilde w\|_{\rm lo}`$, by Lemma <a href="#lem:E_bounds" data-reference-type="ref" data-reference="lem:E_bounds">11</a>(iv). Moreover, by Lemmas <a href="#lem:E_bounds" data-reference-type="ref" data-reference="lem:E_bounds">11</a>(iv) and <a href="#lem:E_rk" data-reference-type="ref" data-reference="lem:E_rk">10</a>, $`|\Delta\alpha(s)|\le CM(\|\tilde w(s)\|_{\rm lo}+\|\delta h_{\rm rk}(s)\|_{\mathcal Y_{\rm lo}})`$ and $`\|\delta h_{\rm rk}(s)\|_{H^3_{1/4}\cap H^4_{5/8}}\le C\int_0^s(1+(s-s')^{-1/4})|\Delta\alpha(s')|ds'`$; a Volterra–Gronwall argument for the weakly singular kernel gives $`\sup_{s'\le s}|\Delta\alpha(s')|+\|\delta h_{\rm rk}\|_{L^\infty(0,s;H^3_{1/4}\cap H^4_{5/8})}\le C(M)\,y(s)`$. *Viscous terms.* $`|\langle L\tilde h_2,\tilde w\rangle_{\rm lo}|\le C\|\tilde h_2\|_{\mathcal Y}\|\tilde w\|_{\mathcal Y}`$ after one integration by parts (the lower hierarchical level $`k_{\rm lo}=k-1`$ carries two derivatives of $`L`$ onto $`\partial^{k-1}`$ of each factor), which is $`\le CM^2`$; the terms with $`Lh_{\rm rk}`$ are bounded likewise by $`CM^2\cdot M`$ (Lemma <a href="#lem:E_rk" data-reference-type="ref" data-reference="lem:E_rk">10</a>), uniformly in $`\delta_i\le1`$. Altogether, $`\|\tilde w(s)\|^2_{\rm lo}\le C(M)\int_0^sy(s')^2\,ds'+C(M)(\delta_1+\delta_2)M^2`$ (note $`\tilde w(0)=0`$), hence $`y(s)^2\le C(M)(\delta_1+\delta_2)M^2e^{C(M)s}`$ by Gronwall, and $`\|w\|_{\rm lo}\le y+\|\delta h_{\rm rk}\|_{\rm lo}\le C(M)y`$. ◻

</div>

<div class="proof">

*Proof of Theorem <a href="#thm:purestep" data-reference-type="ref" data-reference="thm:purestep">2</a>(1).* Let $`h^\delta`$ ($`0<\delta\le1`$) be the viscous solutions of Proposition <a href="#prop:E_viscous" data-reference-type="ref" data-reference="prop:E_viscous">3</a>, with $`\|h^\delta(s)\|_{\mathcal Y}\le3\varepsilon`$. By Proposition <a href="#prop:E_lower" data-reference-type="ref" data-reference="prop:E_lower">4</a>, $`\{h^\delta\}`$ is Cauchy in $`C([0,2];\mathcal Y_{\rm lo})`$ as $`\delta\to0`$, with limit $`h`$; as $`\mathcal Y`$ is a Hilbert space and the bound is uniform, $`h(s)\in\mathcal Y`$, $`\|h(s)\|_{\mathcal Y}\le3\varepsilon`$, and $`h`$ is weakly continuous in $`\mathcal Y`$, $`h(0)=\varepsilon h_0`$. Set $`G^\delta=Nh^\delta\to G=Nh`$ in $`C([0,2];\mathcal J)`$. By Lemma <a href="#lem:E_bounds" data-reference-type="ref" data-reference="lem:E_bounds">11</a>(iii) $`\alpha^\delta\to\alpha`$ uniformly, so $`h_{\rm rk}[\alpha^\delta]\to h_{\rm rk}[\alpha]`$ in $`C([0,2];\mathcal Y)`$ (Lemma <a href="#lem:E_rk" data-reference-type="ref" data-reference="lem:E_rk">10</a>) and $`\tilde h^\delta\to\tilde h`$ in $`C([0,2];\mathcal Y_{\rm lo})`$ with $`\tilde h^\delta`$ bounded in $`\mathcal Y`$. The uniform dissipation bound gives $`u^{1/2}\tilde h^\delta\rightharpoonup u^{1/2}\tilde h`$ weakly in $`L^2(0,2;\mathcal Y)`$, so $`\int_0^2\mathsf D(\tilde h)\le\liminf\int\mathsf D(\tilde h^\delta)\le C_2\varepsilon^2`$, which gives (b) of Definition <a href="#def:E_solution" data-reference-type="ref" data-reference="def:E_solution">1</a>. To pass to the limit in the equation tested against $`\vartheta\in C_c^\infty(\mathbb R\times[0,2))`$: the terms $`\int\!\!\int h^\delta(\vartheta_s-u\vartheta)`$ converge; $`\delta\int\!\!\int h^\delta L\vartheta\to0`$; and $`\int\!\!\int N_{1/4}^{-1}\mathcal P(G^\delta)\vartheta=\int\!\!\int\mathcal P(G^\delta)\vartheta'`$, $`\vartheta'=(N_{1/4}^{-1})^*\vartheta`$ (the function whose Mellin transform on $`\operatorname{Re}\mu=-\frac14`$ is $`\widehat\vartheta(\mu)/N(-\mu)`$, which is $`O(e^{-z/2+\epsilon z})`$ at $`+\infty`$ and $`O(e^{z/2-\epsilon z})`$ at $`-\infty`$ and so a bounded functional on $`\mathcal J`$), where $`\mathcal P(G^\delta)\rightharpoonup\mathcal P(G)`$ weakly in $`\mathcal J`$ because $`b^\delta\to b`$ uniformly (Lemma <a href="#lem:E_Q" data-reference-type="ref" data-reference="lem:E_Q">7</a>(ii) and $`G^\delta\to G`$ in $`\mathcal J`$) and $`DG^\delta`$, $`G^\delta`$ are bounded in $`L^2_\sigma`$ and converge in distributions. Hence $`h\in\mathcal S_2(\varepsilon h_0)`$; the stated bounds follow from Proposition <a href="#prop:E_apriori" data-reference-type="ref" data-reference="prop:E_apriori">2</a> (with $`C_0:=\max(3,C_2)`$, $`C_2`$ the constant there) and Lemma <a href="#lem:E_rk" data-reference-type="ref" data-reference="lem:E_rk">10</a>, and $`h\in C([0,2];\mathcal Y_{\rm lo})`$. Uniqueness in $`\mathcal S_T(\varepsilon h_0)`$ is Proposition <a href="#prop:E_lower" data-reference-type="ref" data-reference="prop:E_lower">4</a> with $`\delta_1=\delta_2=0`$ (any two solutions are bounded in $`L^\infty(0,T;\mathcal Y)`$ by the definition of a solution). ◻

</div>

## The horizon and the physical solution

Write $`V_{\widetilde G}(\lambda)=-\frac1\pi\int\kappa(z-\rho)\widetilde G(z)\,dz`$ with $`\rho=\ln\lambda`$, $`\kappa(t):=e^{t/2}\ln(1+e^{-t})`$; $`\kappa`$ is smooth, $`\kappa(t)\le Ce^{-t/2}`$ ($`t\ge0`$), $`\kappa(t)\le C(1+|t|)e^{t/2}`$ ($`t\le0`$), and the same for $`\kappa'`$.

<div id="lem:E_V" class="lem">

**Lemma 15**. *For $`\widetilde G\in L^2_{1/4}`$: $`|V_{\widetilde G}(\lambda)|\le C\lambda^{1/4}\|\widetilde G\|_{L^2_{1/4}}`$ and $`|\partial_\rho V_{\widetilde G}(\lambda)|\le C\lambda^{1/4}\|\widetilde G\|_{L^2_{1/4}}`$.*

</div>

<div class="proof">

*Proof.* $`\int|\kappa(z-\rho)||\widetilde G|\le\|e^{z/4}\kappa(\cdot-\rho)\|_{L^2}\|\widetilde G\|_{L^2_{1/4}}`$ and $`\|e^{z/4}\kappa(\cdot-\rho)\|_{L^2}=e^{\rho/4}\|e^{t/4}\kappa\|_{L^2}`$, finite by the decay of $`\kappa`$. Same for $`\kappa'`$. ◻

</div>

<div class="proof">

*Proof of Theorem <a href="#thm:purestep" data-reference-type="ref" data-reference="thm:purestep">2</a>(2).* Let $`h`$ be the solution of part (1), $`\widetilde G=Nh\in C([0,2];L^2_{1/4})`$, $`\|\widetilde G(s)\|_{\mathcal J}\le C\varepsilon`$. The function $`\Phi(s,r):=-1+\frac12V_{\widetilde G(s)}(r^2)`$ is continuous on $`[0,2]\times(0,1]`$, with $`|\Phi+1|\le C\varepsilon r^{1/2}`$ by Lemma <a href="#lem:E_V" data-reference-type="ref" data-reference="lem:E_V">15</a> ($`\lambda=r^2`$), and Lipschitz in $`r`$ on $`[r_*,1]`$ with constant $`C\varepsilon r_*^{-1}`$ (since $`|\partial_r V|=2r^{-1}|\partial_\rho V|`$). By Peano and Gronwall (in $`r`$), $`r'=\Phi(s,r)`$, $`r(0)=1`$ has a unique solution as long as $`r>0`$. For $`\varepsilon`$ small $`r'\in[-1-C\varepsilon,-1+C\varepsilon]`$, so $`r`$ decreases strictly and reaches $`0`$ at a unique $`s_\infty\in[(1+C\varepsilon)^{-1},(1-C\varepsilon)^{-1}]=1+O(\varepsilon)\subset(\frac12,\frac32)`$, with $`r'(s)\to-1`$ as $`s\uparrow s_\infty`$ (because $`|\Phi+1|\le C\varepsilon r^{1/2}\to0`$) and $`r(s)\ge\frac12(s_\infty-s)`$. Hence $`\tau(s)=\int_0^sds'/r(s')\to\infty`$ (logarithmically), and $`s\mapsto\tau`$ is a bijection $`[0,s_\infty)\to[0,\infty)`$. By Lemma <a href="#lem:E_reduction" data-reference-type="ref" data-reference="lem:E_reduction">4</a>(b) the function $`G(v,\tau)=\widetilde G(\lambda v,s(\tau))`$ solves <a href="#eq:E_phys" data-reference-type="eqref" data-reference="eq:E_phys">[eq:E_phys]</a> in $`\mathcal D'`$ on $`[0,\infty)`$, and $`c_l=2-V_G`$, $`c_\omega=-c_l/2`$ solve the gauge conditions of the Main Theorem. Since $`a(\widetilde G(s))=0`$, and $`a(F(\lambda\,\cdot))=\lambda^{1/2}a(F)`$ by the substitution $`y=\lambda t`$ in the defining integral, $`a(G(\cdot,\tau))\equiv0`$. For the decay, $`\|G(\tau)\|_{L^2_\sigma}=\lambda^\sigma\|\widetilde G(s)\|_{L^2_\sigma}\le C\varepsilon r^{2\sigma}`$ ($`\sigma\in[\frac14,\frac58]`$; here $`\|F\|_{L^2_\sigma}\le\|F\|_{\mathcal J}`$ because $`e^{-2\sigma z}\le e^{-z/2}+e^{-5z/4}`$), and $`\frac{d\ln r}{d\tau}=r'(s)=-1+O(\varepsilon r^{1/2})`$ gives $`|\ln r(\tau)+\tau|\le C\varepsilon\int_0^\infty r^{1/2}d\tau=C\varepsilon\int_0^{s_\infty}r^{-1/2}ds\le C\varepsilon`$, so $`r(\tau)\le e^{C\varepsilon}e^{-\tau}`$ and $`\|G(\tau)\|_{L^2_\sigma}\le C\varepsilon e^{-2\sigma\tau}`$. ◻

</div>

<div id="prop:E_balance" class="prop">

**Proposition 5** (Weak-edge balance: no $`\delta(X-1)`$ defect). *Let $`G\in\mathcal G=H^1_{1/4}\cap H^{5/4}_{5/8}`$ be real with $`a(G)=0`$ (for instance $`G=G(\cdot,\tau)`$ of Theorem <a href="#thm:purestep" data-reference-type="ref" data-reference="thm:purestep">2</a>(2); the dilation $`G\mapsto G(\lambda\,\cdot)`$ preserves $`\mathcal G`$ and $`a(G)=0`$), and let $`\Omega=v^{-1/2}(1+G(\ln v))\mathbf 1_{v>0}`$, $`v=X-1`$, $`U_X=H[\Omega]`$. Let $`F(w):=\frac1{\pi i}\int\frac{\Omega(t)}{t-w}\,dt`$, holomorphic in $`\operatorname{Im}w>0`$ with boundary value $`F(X+i0)=\Omega+iU_X`$, and define the regularized product by $`U_X\Omega:=\frac12\operatorname{Im}\,[F(\cdot+i0)^2]`$ (the limit of $`\operatorname{Re}F\operatorname{Im}F(\cdot+iy)`$ as $`y\downarrow0`$ in $`\mathcal D'`$). Then
``` math
\begin{equation}
\label{eq:E_balance}
U_X\Omega=\bigl(\Omega\,U_X\bigr)\big|_{X\ne1}-\tfrac\pi2\,\delta(X-1),
\end{equation}
```
with $`\Omega U_X\in L^1_{\rm loc}`$ the pointwise product, i.e. the $`\delta`$-coefficient is exactly $`-\frac\pi2`$, independent of $`G`$. Consequently, for the pair of Theorem <a href="#thm:purestep" data-reference-type="ref" data-reference="thm:purestep">2</a>(2), $`\Theta=\frac\pi2\mathbf 1_{v>0}`$, the $`\Omega`$-equation $`\Omega_\tau+\partial_X\bigl((U+c_lX)\Omega\bigr)-(U_X+c_l)\Omega=c_\omega\Omega+\Theta_X`$ holds in $`\mathcal D'(\mathbb R\times(0,\infty))`$ with $`B=A^2=1`$.*

</div>

<div class="proof">

*Proof.* *Step 1 (Hölder density).* Put $`g:=v^{-1/2}G`$ on $`v>0`$ and $`\phi(z):=e^{-5z/8}G(z)\in H^{5/4}(\mathbb R)\subset C^{0,3/4}\cap L^\infty`$. Then $`g(v)=v^{1/8}\phi(\ln v)`$ and, for $`0<v'<v\le1`$, $`|g(v)-g(v')|\le\|\phi\|_\infty|v^{1/8}-v'^{1/8}|+v'^{1/8}\|\phi\|_{C^{0,3/4}}\ln(v/v')^{3/4}\le C|v-v'|^{1/8}`$ (put $`v'=tv`$ and use $`\ln(1/t)^{3/4}t^{1/8}\le C(1-t)^{1/8}`$ on $`(0,1)`$); also $`g(v)\to0`$ as $`v\downarrow0`$. Hence $`g\in C^{0,1/8}([0,1])`$ with $`g(0)=0`$; and $`\int_1^\infty|g|\,dv/v=\int_{z>0}e^{-z/2}|G|\,dz\le\sqrt2\,\|G\|_{L^2_{1/4}}<\infty`$.

*Step 2 (decomposition of $`F`$).* For $`\bar\Omega=v^{-1/2}\mathbf 1_{v>0}`$ one has $`\frac1{\pi i}\int\bar\Omega/(t-w)\,dt=(w-1)^{-1/2}`$ (principal branch, $`\operatorname{Im}w>0`$); its boundary value is $`\bar\Omega-i(1-X)^{-1/2}\mathbf 1_{X<1}=\bar\Omega+iH[\bar\Omega]`$. Hence $`F(w)=(w-1)^{-1/2}+\Phi(w)`$ with $`\Phi(w)=\frac1{\pi i}\int_0^\infty\frac{g(t)}{t+1-w}\,dt`$ the Cauchy integral of $`g`$. By the Plemelj–Privalov theorem (\[?, §§16–19\]), since $`g`$ is $`C^{0,1/8}`$ near $`v=0`$ and integrable at infinity against $`dt/t`$, $`\Phi`$ extends to a $`C^{0,1/8}`$ function on $`\{\operatorname{Im}w\ge0\}`$ near $`w=1`$ with boundary values $`\Phi(X+i0)=g+iH[g]`$. At $`X=1`$: $`g(0)=0`$ and $`H[g](1)=a(G)=0`$, so $`\Phi(1)=0`$ and $`|\Phi(w)|\le C|w-1|^{1/8}`$ for $`w`$ in the closed upper half plane near $`1`$. (For the $`\delta`$-coefficient below only boundedness of $`\Phi`$ near $`w=1`$ is needed, since then $`2(w-1)^{-1/2}\Phi=O(|w-1|^{-1/2})\in L^1_{\rm loc}`$; this part of the argument therefore does not use $`a(G)=0`$.)

*Step 3 (the square).* $`F^2=(w-1)^{-1}+2(w-1)^{-1/2}\Phi+\Phi^2`$. As $`y\downarrow0`$ the first term converges in $`\mathcal D'`$ to $`(X-1+i0)^{-1}=\mathrm{p.v.}\frac1{X-1}-i\pi\delta(X-1)`$; the second is dominated near $`X=1`$ by $`C|w-1|^{-3/8}\in L^1_{\rm loc}`$ and converges in $`L^1_{\rm loc}`$ to the pointwise boundary product, as does the third (bounded). Away from $`X=1`$ all boundary values are continuous. Taking $`\frac12\operatorname{Im}`$, the p.v. term drops out, the $`\delta`$-term gives $`-\frac\pi2\delta(X-1)`$, and the remainder is $`\operatorname{Re}F\operatorname{Im}F=\Omega U_X`$ pointwise on $`X\ne1`$ (it equals $`\Omega U_X\sim v^{-1/2}\in L^1_{\rm loc}`$ for $`X>1`$ and vanishes for $`X<1`$ where $`\Omega=0`$). This is <a href="#eq:E_balance" data-reference-type="eqref" data-reference="eq:E_balance">[eq:E_balance]</a>.

*Step 4 (the $`\Omega`$-equation).* Write the equation as $`\Omega_\tau+\partial_X(W\Omega)-U_X\Omega-c_l\Omega=c_\omega\Omega+\Theta_X`$ with $`W=U+c_lX`$, $`W(1)=0`$ (on $`v>0`$ this is the same as $`\Omega_\tau+W\Omega_X=\dots`$ because $`W_X=U_X+c_l`$). (i) $`W\Omega=v^{1/2}(c_l+QG)(1+G)\mathbf 1_{v>0}`$ is continuous, vanishes at $`v=0`$ ($`QG\in C_0`$ by Lemma <a href="#lem:E_Q" data-reference-type="ref" data-reference="lem:E_Q">7</a>) and is $`W^{1,1}_{\rm loc}`$ (its derivative is $`W_X\Omega+W\Omega_X`$, which is in $`L^1_{\rm loc}`$ by the bound on $`v^{-1/2}|DG|`$ in (ii) below), so $`\partial_X(W\Omega)`$ is the pointwise derivative and carries no $`\delta`$. (ii) $`\Omega_\tau=v^{-1/2}G_\tau\mathbf 1_{v>0}`$ with no boundary term since the cut-off $`\mathbf 1_{v>0}`$ does not depend on $`\tau`$; by <a href="#eq:E_phys" data-reference-type="eqref" data-reference="eq:E_phys">[eq:E_phys]</a>, $`G_\tau=-(c_l+QG)DG+\frac12QG(1+G)`$, and $`v^{-1/2}|DG|\in L^1_{\rm loc}`$ since $`\int_{z<0}e^{z/2}|DG|\,dz\le\|DG\|_{L^2_{5/8}}(\int_{z<0}e^{9z/4})^{1/2}<\infty`$, while $`v^{-1/2}|QG(1+G)|\le Cv^{-1/2}`$. So $`\Omega_\tau\in L^1_{\rm loc}`$. (iii) By <a href="#eq:E_balance" data-reference-type="eqref" data-reference="eq:E_balance">[eq:E_balance]</a> the term $`-U_X\Omega`$ contributes the $`\delta`$-part $`+\frac\pi2\delta(X-1)`$, and $`\Theta_X=\frac\pi2\delta(X-1)`$ on the right; they cancel. All remaining terms are $`L^1_{\rm loc}`$ functions on which the equation holds pointwise a.e. on $`v>0`$ by <a href="#eq:E_phys" data-reference-type="eqref" data-reference="eq:E_phys">[eq:E_phys]</a> (and trivially on $`v<0`$). Hence the equation holds in $`\mathcal D'`$. ◻

</div>

[^1]: Independent Researcher. E-mail: `bryansanchez.bas@gmail.com`; ORCID: [`0009-0000-6080-5407`](https://orcid.org/0009-0000-6080-5407).

[^2]: Preprint. Not peer reviewed.
