# Differences from the supplied VLM script

This repository is a standalone reimplementation, not a wrapper around the
original monolithic `VortexLatticeMethod.m`. That choice makes the comparison
use one geometry definition and removes several sources of numerical bias.

## Geometry consistency

The supplied script specifies:

```matlab
cr = 12;
ct = 3.5;
s  = 45.50/2;
S  = 105.0;
```

Those dimensions imply a trapezoidal planform area of

```text
S = (cr + ct)*s = 352.625 m^2,
```

not `105 m^2`. The new package calculates reference area directly from root
chord, taper and span so both solvers use the same internally consistent area.

## Mean aerodynamic chord

The supplied script assigns

```matlab
lambda = atan((cr-ct)/s);
```

and then uses `lambda` in the trapezoidal mean-aerodynamic-chord equation.
That equation requires the taper ratio `ct/cr`, not an angle. The package uses

```matlab
taper = ct/cr;
MAC = (2/3)*cr*(1+taper+taper^2)/(1+taper);
```

## Linear algebra

The original `C_inv = inv(C_mat)` has been replaced by backslash solves. This
is more accurate and avoids explicitly forming a dense inverse.

## Pressure coefficient

The expression labelled `Cp_ref` in the supplied VLM divides circulation by
`Uinf*c_loc*dy`, which is not dimensionless. The new VLM does not label this
quantity as surface `Cp`. Full-body pressure is reported only by the closed
source–doublet solver using Bernoulli's equation after reconstructing the
surface velocity.

## Reynolds number

Neither inviscid solver contains a Reynolds-dependent model. The old script
used Reynolds number only to infer a freestream speed from atmosphere data.
The comparison package asks for freestream speed directly so the output is not
mistaken for a viscous Reynolds-number prediction.

## Force evaluation

The VLM force is evaluated at each bound-vortex midpoint. The singular bound
self term is omitted, but the horseshoe's trailing legs are retained. This is
necessary for induced drag; evaluating force at the 3/4-chord tangency point
would incorrectly use a local velocity whose normal component was forced to
zero by construction.
