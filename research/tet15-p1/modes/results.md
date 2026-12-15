# Concentrated modes and converged solutions: results

Study of 2026-12-10/11 following `../plan-concentrated-modes.md`. All runs in Carina
(branch punch at 969859c plus the untracked scripts in this directory), TET15-P1,
J2 perfectly plastic, mu = 1e9 Pa, kappa/mu = 1e4, yield 1e6 Pa, quasi-static,
direct linear solver. Host cee-compute054. Raw outputs in `runs/cee/`.

Question: the stability section of the paper finds, on unstructured and perturbed
meshes, a few modes of the plastic-flow tangent whose volume change (r_v >= 0.1) is
concentrated in a few elements. Do such modes affect converged nonlinear solutions?

## Stage 1: tangent spectra at converged punch states (case B)

`state_modes.jl`: the twenty lowest eigenpairs of the symmetrized tangent at each of
the twenty converged output states, with zeta = v'Kv / (mu * int |grad v|^2),
r_v = int (div v)^2 / int |grad v|^2, and the share of int (div v)^2 carried by the
three (div3) and ten (div10) elements that carry most of it.

Softest mode (the one with the smallest eigenvalue); max r_v is over the twenty modes.

| level | free DOFs | t    | zeta   | r_v    | div3 | div10 | max r_v (20) |
|-------|-----------|------|--------|--------|------|-------|--------------|
| a/2   | 13013     | 0.05 | 0.0146 | 0.0090 | 0.30 | 0.57  | 0.035        |
| a/2   |           | 0.25 | 0.0111 | 0.0169 | 0.39 | 0.66  | 0.028        |
| a/2   |           | 0.50 | 0.0113 | 0.0431 | 0.49 | 0.71  | 0.043        |
| a/2   |           | 0.75 | 0.0148 | 0.0669 | 0.36 | 0.69  | 0.067        |
| a/2   |           | 1.00 | 0.0195 | 0.0899 | 0.49 | 0.70  | 0.090        |
| a/4   | 82521     | 0.05 | 0.0145 | 0.0065 | 0.27 | 0.57  | 0.011        |
| a/4   |           | 0.25 | 0.0123 | 0.0301 | 0.41 | 0.69  | 0.032        |
| a/4   |           | 0.50 | 0.0130 | 0.0619 | 0.31 | 0.64  | 0.062        |
| a/4   |           | 0.75 | 0.0179 | 0.0809 | 0.26 | 0.60  | 0.081        |
| a/4   |           | 1.00 | 0.0254 | 0.0802 | 0.26 | 0.59  | 0.080        |

- No mode among the twenty lowest reaches r_v = 0.1 at any state on either level.
- The softest mode is a global mode (largest amplitude on the axis under the punch).
  Its volume change concentrates in elements at the punch edge (r ~ a, top face),
  where the elastic response under the singular edge stress is compressive. Under
  refinement at fixed t, that concentration spreads over more elements (div3 at
  t = 1: 0.49 -> 0.26) and r_v at t = 1 decreases (0.090 -> 0.080), the opposite of
  a spurious dilatational mode, whose r_v does not decrease under refinement.
- The softest zeta increases under refinement (t = 1: 0.0195 -> 0.0254); no soft
  mode emerges with refinement. (zeta here is not comparable with the stability
  section's zeta_inf = 1/8, which assumes a fixed whole boundary.)
- The a/8 states (517k DOFs) are being produced for a third point of the trend.
- Earlier tangents at Newton iterates (not converged states) of the a/4 run differ:
  the indefinite iterate analyzed in `prototype/tangent_modes_out.txt` had a
  negative mode with r_v 0.075 localized at the punch edge. Such iterates are
  transient; no trace of them remains in the converged states.

## Stage 3: homogeneous uniaxial compression of the unit cube

`cube_flow.jl`: cube [0,1]^3, u_x = 0 on x-, u_y = 0 on y-, u_z = 0 on z-,
u_z = -0.2 t on z+, lateral faces x+ and y+ free, twenty stops to t = 1. The
exact solution is homogeneous: u = A x with A diagonal, force = sigma_y / (1 - 0.2 t)
on z+, J = exp(theta) element by element. Any inhomogeneity of the converged field,
and any mismatch between the pointwise J and the projected volumetric strain
theta, is a discretization effect. Meshes from `cube_meshes.jl`: Freudenthal
(structured) N = 6, 8; perturbed Freudenthal (delta 0.25, seed 1) N = 5, 7, 8, the
meshes on which the linearized study found localized modes; Cubit free meshes
n = 8, 10.

Baselines (no perturbation), worst stop over the twenty:

| mesh           | elements | max nodal deviation / (U t) | max |J - exp(theta)| | force error |
|----------------|----------|-----------------------------|----------------------|-------------|
| Freudenthal 6  | 1296     | 6.1e-5                      | 5.4e-5               | 9e-4        |
| Freudenthal 8  | 3072     | 8.6e-5                      | 8.9e-5               | 1e-3        |
| perturbed 5    | 750      | 8.4e-6                      | 4.1e-6               | 3e-4        |
| perturbed 7    | 2058     | 8.4e-5                      | 2.8e-4               | 2e-6        |
| perturbed 8    | 3072     | 6.3e-5                      | 5.3e-4               | 1e-6        |
| Cubit 8        | 4072     | 1.6e-4                      | 3.0e-4               | 2e-6        |
| Cubit 10       | 7752     | 1.3e-4                      | 8.7e-4               | 2e-3        |

- The converged fields are homogeneous to within 1.6e-4 of the imposed displacement
  on every mesh, structured and unstructured alike. No element-scale pattern is
  present. (The force error on the Freudenthal meshes and Cubit 10 at late stops is
  the solver tolerance, not a mesh effect: the same meshes give 1e-6 at other stops.)

Tangent spectra at the converged cube states 1, 4, 10, 20 (`state_modes.jl`), all
four meshes perturbed 7, perturbed 8, Freudenthal 8, Cubit 8: the twenty lowest
modes have r_v <= 0.038, div3 <= 0.07, grad3 <= 0.04. They are global modes (the
free lateral faces make zeta small, 0.003 to 0.05). The localized dilatational
eigenvectors of the linearized study are not among the softest modes of the
nonlinear tangent at the homogeneous plastic state.

Seeded runs (`--seed-random amp 3`): after the second converged stop (t = 0.1), before the step to the third, every free
DOF is perturbed by a random vector scaled to a maximum nodal displacement of
amp * h (strain of order amp); the run continues from the perturbed start.
Meshes: Freudenthal 8, perturbed 7, Cubit 10. Yield strain sigma_y / E = 3.3e-4.

| amp (strain) | outcome on all three meshes |
|--------------|-----------------------------|
| 1e-4         | returns to the homogeneous solution; part of the perturbation persists for a few stops (Cubit 10: deviation 1.9e-4 at stop 3, baseline 4.6e-5) and is gone by stop 10; final fields equal the baselines |
| 3e-4         | returns to the homogeneous solution within the seeded step; later stops equal the baselines |
| 1e-3         | the residual becomes NaN in the seeded step on every mesh; step reduced below the minimum, run stops |
| 1e-2, 1e-1   | first attempts were void (perturbation not applied; outputs equal the baselines, in runs/cee/*seed0.1*, *seed0.01*); the reruns with the fix crashed with a domain error at the seeded step |

The persistence of part of a sub-yield perturbation is a property of perfect
plasticity (the strain is not unique at fixed stress on the yield surface), not of
the element: it decays as loading proceeds and leaves no inhomogeneity.

## Stage 1 continued: a/8 (511261 free DOFs)

Softest mode at the same times on the three levels:

| t    | r_v a/2 | r_v a/4 | r_v a/8 | zeta a/2 | zeta a/4 | zeta a/8 | div3 a/8 |
|------|---------|---------|---------|----------|----------|----------|----------|
| 0.25 | 0.017   | 0.030   | 0.060   | 0.0111   | 0.0123   | 0.0147   | 0.13     |
| 0.50 | 0.043   | 0.062   | 0.083   | 0.0113   | 0.0130   | 0.0158   | 0.11     |
| 0.75 | 0.067   | 0.081   | 0.095   | 0.0148   | 0.0179   | 0.0211   | 0.10     |
| 1.00 | 0.090   | 0.080   | 0.091   | 0.0195   | 0.0254   | 0.0273   | 0.10     |

- No mode among the twenty lowest reaches r_v = 0.1 at any state on any level
  (largest: 0.095, a/8, t = 0.75).
- At early and intermediate times r_v rises with refinement; at t = 1 it stays
  between 0.08 and 0.09 on all three levels. The softest stiffness rises with
  refinement at every time, so no soft mode emerges.
- The volume change of the softest mode spreads with refinement: three elements
  carry 0.39 to 0.49 of it at a/2 and about 0.10 at a/8.
- a/8 states 10, 15, 20 analyzed; states 1, 5, 6 in state_modes-B-h8-early.out.

## Stage 2: pointwise volume change in the converged punch fields

`punch_mismatch.jl`: per element, the maximum over the quadrature points of
|J - exp(theta)|, J = det F pointwise and theta the projected (element-wise linear)
volumetric strain; this is the volume change that the projection does not control.
Binned by the distance d of the element centroid from the punch edge circle
(r = a, z = H) in units of h. Punch radius a = 1 mm, h = a/2, a/4, a/8.

| level | t    | max, d < h | max, h <= d < 2h | max, 2h <= d < 4h | mean, d >= 1 mm | pointwise J range | punch force |
|-------|------|------------|------------------|-------------------|-----------------|-------------------|-------------|
| a/2   | 0.25 | 0.12       | 0.039            | 2.4e-3            | 1.2e-4          | 0.88 to 1.09      |             |
| a/4   | 0.25 | 0.27       | 0.067            | 7.9e-3            | 3.6e-5          | 0.73 to 1.24      |             |
| a/8   | 0.25 | 0.46       | 0.114            | 2.3e-2            | 1.2e-5          | 0.71 to 1.46      |             |
| a/2   | 1.00 | 0.30       | 0.118            | 1.7e-2            | 9.7e-4          | 0.70 to 1.29      | 14.657 N    |
| a/4   | 1.00 | 0.86       | 0.312            | 2.6e-2            | 3.0e-4          | 0.29 to 1.86      | 14.112 N    |
| a/8   | 1.00 | 2.52       | 0.887            | 1.9e-1            | 1.0e-4          | 0.016 to 3.52     | 14.041 N    |

(mean over d >= 1 mm computed from the bins at and beyond 1 mm; a/2 bins [2,inf)h,
a/4 [4,inf)h, a/8 [8,inf)h.)

- In the two layers of elements at the punch edge the converged displacement field
  has pointwise volume changes of order one that grow with refinement (first-layer
  maximum at t = 0.25: 0.12, 0.27, 0.46). The exact solution is nearly isochoric
  everywhere; its strain is unbounded at the edge of a flat punch. The element
  accommodates the unbounded strain with volume change that the projection does
  not penalize. This is the finite-deformation form of the uncontrolled
  dilatational content, and it is present in the converged solution at the
  singularity.
- Away from the edge the uncontrolled volume change decreases under refinement:
  the mean beyond 1 mm from the edge falls about threefold per level at t = 0.25
  and at t = 1. (An earlier version of this note gave 1.5e-4 and 2.3e-4 for a/2
  and a/4 at t = 1; those were computed from the wrong bins.)
- At the edge, the largest value roughly triples per level at t = 1
  (0.30, 0.86, 2.52) and does not level off at a/8. At a/8 one edge element
  reaches pointwise volume ratios 0.016 to 3.5; elements above 1e-2 reach the
  third and fourth layers (471 elements with 2h <= d < 4h).
- The punch force converges regardless: the change between levels falls from
  0.55 N to 0.07 N, a factor of about 7.7.
- In the unit cube (homogeneous flow, no singularity, Cubit and perturbed meshes)
  the same quantity is at most 6.4e-4 at any state and no element exceeds 1e-3.

## Conclusion (revised 2026-12-14, a/8 complete)

1. Homogeneous isochoric plastic flow on the unstructured and perturbed meshes
   where the linearized study found localized dilatational modes: the converged
   solutions are homogeneous to the solver tolerance, the nonlinear tangent has
   no localized dilatational mode among its softest modes, perturbations up to
   the yield strain return to the homogeneous solution, and the uncontrolled
   volume change is below 1e-3 in every element. The localized modes of the
   linearized study do not affect these converged solutions.

2. The punch problem, with a strain singularity at the punch edge: the converged
   fields carry pointwise volume change that the projection does not control,
   concentrated at the edge. There it grows with refinement without leveling off
   (largest value at t = 1: 0.30, 0.86, 2.52); away from the edge it falls about
   threefold per level. The punch force converges (change between levels 0.55 N,
   then 0.07 N). The softest tangent modes at converged states stay global, below
   r_v = 0.1, and stiffen with refinement.

Answer to the question: the localized modes of the linearized study do not
appear in converged solutions of smooth plastic flow. At a strain singularity
the element does produce uncontrolled volume change, confined to a neighborhood
of the singularity that shrinks with refinement, growing in magnitude there, and
without effect on the converged force.

Suggested body statement (not applied; user review): "In homogeneous plastic
flow on the meshes where the localized modes were found, converged solutions
show no trace of them. At the edge of the flat punch, where the exact strain is
unbounded, the converged displacement field carries pointwise volume change
that the projected volumetric strain does not control. It is confined to the
elements next to the edge, grows there under refinement, and decreases away
from the edge; the punch force converges."

## Referee corrections (2026-12-14)

- The cube test is close to a patch test: the homogeneous solution lies in the
  discrete space and the tangent has a Cholesky factor, so it shows only that
  the solution does not move into the modes, not that the modes are harmless.
- The punch-edge volume change is not attributed: it was not measured for the
  other elements, so whether it is a property of TET15-P1 or of the singular
  problem is open.
- "Confined to the elements next to the edge" was too strong: at a/8, t = 1,
  elements above 1e-2 extend to d = 4h (count 123, 367, 1086 at a/2, a/4, a/8).
- The largest r_v of the twenty modes rises under refinement at t = 0.75
  (0.067, 0.081, 0.095); the threshold 0.1 does not discriminate here.
- Paper text as committed is in ~/Repos/tet15-p1-paper (sec:converged-modes).
