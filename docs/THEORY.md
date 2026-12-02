# Formulation and implementation notes

## 1. Common flow model

Both solvers assume a steady incompressible perturbation potential satisfying

\[
\nabla^2\phi=0, \qquad
(\mathbf V_\infty+\nabla\phi)\cdot\mathbf n=0.
\]

They therefore model induced effects but not viscosity, separation or stall.

## 2. Vortex lattice method

Each mean-surface panel carries a horseshoe vortex. Its bound segment is at the
quarter-panel-chord and its collocation point is at the three-quarter-panel-
chord. For unit circulation, the Biot–Savart influence is \(\mathbf v_{ij}\).
The circulation follows from

\[
\sum_j (\mathbf v_{ij}\cdot\mathbf n_i)\Gamma_j
=-\mathbf V_\infty\cdot\mathbf n_i.
\]

Forces are evaluated from the local velocity and bound segment,

\[
\Delta\mathbf F_j=\rho\Gamma_j
\left(\mathbf V_{\mathrm{local},j}\times\Delta\mathbf l_j\right).
\]

For this force calculation the induced velocity is evaluated at each bound
vortex midpoint. The singular bound self term is omitted in the principal-
value sense, while that horseshoe's two trailing legs are retained. Evaluating
the force at the 3/4-chord tangency point would incorrectly suppress the local
normal velocity that produces induced drag.

Semi-infinite wake legs are evaluated analytically; no finite-wake truncation
is used by the VLM implementation.

## 3. Constant source–doublet method

The upper, lower and tip surfaces form a closed body. Constant source and
doublet distributions are placed on every body panel. Sources enforce the
normal-flow condition:

\[
\sigma_j=\mathbf V_\infty\cdot\mathbf n_j.
\]

For the sign convention used in the code, the source potential coefficient is

\[
B_{ij}=\frac{1}{4\pi}\int_{S_j}\frac{1}{r}\,\mathrm dS,
\]

and the doublet coefficient is

\[
C_{ij}=\frac{1}{4\pi}\int_{S_j}
\mathbf n_j\cdot\frac{\mathbf x_i-\mathbf x'}{r^3}\,\mathrm dS.
\]

The interior-side limiting coefficient is \(C_{ii}=-1/2\). Off-diagonal
doublet coefficients are evaluated from a signed solid angle. Source panels use
triangle-fan Duffy quadrature, including an analytic cancellation of the
integrable \(1/r\) self singularity.

Let \(T\) map the body doublets at the upper and lower trailing-edge panels to
the wake potential jump. The linear system is

\[
\left(C_b+C_wT\right)\boldsymbol\mu
=-B\boldsymbol\sigma,
\qquad
\boldsymbol\mu_w=T\boldsymbol\mu.
\]

The wake contains doublets only and is aligned with the global positive
\(x\)-axis. It is a mathematical cut in the potential and is not included in
the pressure-force integration.

## 4. Pressure and forces

The doublet strength is the surface perturbation potential for the convention
above. A weighted local least-squares derivative gives \(\nabla_s\mu\), and

\[
\mathbf V_s=\mathbf V_\infty+\nabla_s\mu,
\qquad
C_p=1-\frac{|\mathbf V_s|^2}{V_\infty^2}.
\]

The surface force is integrated as

\[
\Delta\mathbf F_i=-q_\infty C_{p,i}\,\mathbf n_i\,S_i.
\]

Differentiating piecewise-constant doublet values is the least accurate part
of a low-order method. Refine the chordwise mesh and monitor `Cp`, `Cm` and
pressure drag. Higher-order doublet distributions are the appropriate next
step when accurate local pressure gradients are required.

## 5. Sign-convention regression check

For a unit sphere in a uniform flow along \(x\), the exact disturbance
potential at the surface is

\[
\phi=\frac{1}{2}U_\infty x,
\]

and

\[
C_p=1-\frac{9}{4}\left(1-\frac{x^2}{R^2}\right).
\]

`tests/run_tests.m` checks this solution. Reversing either the solid-angle sign
or the `-1/2` diagonal causes that test to fail clearly.
