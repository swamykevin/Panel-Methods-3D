# VLM vs. Source–Doublet Panel Method in MATLAB

An educational, reproducible comparison of two steady three-dimensional
potential-flow solvers:

1. a horseshoe **Vortex Lattice Method (VLM)** on the wing mean surface; and
2. a low-order **constant source–doublet surface panel method** on a closed
   NACA 00xx wing with a force-free doublet wake.

Both solvers use the same planform, panel counts, freestream sweep, reference
area and post-processing definitions. The package compares lift curves,
inviscid drag estimates, pitching moment, spanwise loading and surface pressure.

## Quick start

Requirements: MATLAB R2020b or newer. No additional toolbox is required.

```matlab
run_comparison
```

Results are written to `results/`:

- `comparison_summary.csv`
- `comparison_workspace.mat`
- `global_coefficients.png`
- `spanwise_loading.png`
- `source_doublet_Cp.png`

Change the baseline wing, flow and mesh in `+vlmsd/defaultCase.m`.

If you are migrating from the supplied `VortexLatticeMethod.m`, read
[`docs/MIGRATION_FROM_SUPPLIED_CODE.md`](docs/MIGRATION_FROM_SUPPLIED_CODE.md).

## What is being compared?

| Item | VLM | Source–doublet method |
|---|---|---|
| Geometry | Zero-thickness mean surface | Closed NACA 00xx surface |
| Singularities | Horseshoe vortices | Constant sources and doublets |
| Boundary condition | No penetration at 3/4-panel-chord points | Zero internal perturbation potential |
| Wake | Semi-infinite vortex legs | Constant-doublet wake panels |
| Thickness loading | No | Yes |
| Surface pressure | Loading representation | Full-body `Cp` reconstructed from surface potential |

The source strengths are prescribed from the impermeability condition,

```text
sigma = V_infinity dot n,
```

and the body doublets are obtained from the direct Dirichlet equation

```text
(C_body + C_wake*T_TE) mu = -B_source sigma.
```

`T_TE` applies the upper/lower trailing-edge doublet jump to every wake strip.
The source self-potential is integrated with a Duffy transformation, while the
constant-doublet coefficient is evaluated from the oriented solid angle.

## Validation

Run:

```matlab
addpath('tests')
run_tests
```

The tests include:

- a closed-mesh source-flux check;
- the analytic potential-flow `Cp` distribution on a sphere;
- positive lift-slope and symmetry checks for a matched rectangular wing; and
- matrix-conditioning checks for both solvers.

The sphere case is important: it independently verifies the source sign,
doublet solid-angle sign, `-1/2` interior diagonal and surface-potential
differentiation before a lifting wake is introduced.

## Interpreting the drag comparison

The two drag columns are not identical numerical quantities:

- VLM uses a near-field Kutta–Joukowski force evaluated with induced velocity.
- The source–doublet solver integrates surface pressure on a faceted body.

The low-order source–doublet pressure drag is more mesh-sensitive than lift and
may contain discretisation form drag. Treat the drag plot as a convergence
diagnostic. For publication-quality induced drag, add a common Trefftz-plane
post-processor and perform chordwise/spanwise mesh convergence.

## Assumptions and limitations

- steady, incompressible, inviscid and irrotational flow;
- attached flow at small/moderate angle of attack;
- fixed flat wake with no roll-up;
- symmetric NACA 00xx thickness distribution;
- constant-strength, flat low-order panels;
- no viscous/profile drag, transition, separation or stall;
- no compressibility correction.

VLM and source–doublet results should converge toward similar global lifting
trends for thin wings, but they are not expected to be numerically identical:
the source–doublet model retains thickness and integrates pressure on a closed
body, whereas VLM is a lifting-surface approximation.

## Repository layout

```text
run_comparison.m              Main comparison script
+vlmsd/defaultCase.m          User-editable baseline case
+vlmsd/buildWingMeshes.m      Matched thin/thick wing meshes
+vlmsd/solveVLM.m             Horseshoe VLM solver
+vlmsd/solveSourceDoublet.m   Morino-style surface panel solver
+vlmsd/plotComparison.m       Common post-processing
tests/run_tests.m             Physics/regression tests
docs/THEORY.md                Formulation and sign conventions
docs/MIGRATION_FROM_SUPPLIED_CODE.md  Corrections relative to the source script
```

## Recommended convergence study

Start with `nChord = 4, 6, 8, 12` and `nSpan = 8, 12, 16, 24`. Monitor:

- `dCL/dalpha`;
- `CL` and `Cm` at the reference angle;
- spanwise `cl` away from the tips;
- sphere `Cp` RMS error; and
- matrix reciprocal condition number.

The source–doublet matrix is larger because upper, lower and tip surfaces are
all panelled. Runtime therefore grows much faster than for the matched VLM.

## References

- F. T. Johnson, *A General Panel Method for the Analysis and Design of
  Arbitrary Configurations in Incompressible Flows*, NASA CR-3079, 1980.
- L. L. Erickson, *Panel Methods—An Introduction*, NASA TP-2995, 1990.
- D. L. Ashby, *Potential Flow Theory and Operation Guide for the Panel Code
  PMARC_14*, NASA/TM-1999-209582, 1999.

## License

MIT. See `LICENSE`.
