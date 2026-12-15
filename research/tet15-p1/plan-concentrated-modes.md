# Plan: do the concentrated dilatational modes affect converged solutions?

Question. The linearized softest-mode measurement (perfectly plastic J2 tangent,
uniform flow direction, undeformed unit-cube meshes) finds element-scale modes of
TET15-P1 on unstructured and perturbed meshes whose volume change is concentrated
in a few elements and does not decrease under the refinement measured. The paper
leaves open whether such modes appear in, or alter, converged solutions of
nonlinear computations. This plan closes that question in three stages, cheapest
first, each with a decision criterion. Compute on cee-compute051, never rigel.

## Stage 1. Spectrum of the nonlinear tangent at converged states (punch, Carina)

Tooling: the CARINA_DUMP_TANGENT hook in src/linear_solvers.jl (uncommitted),
extended to write the free-DOF tangent at every converged state at an output
time (today it keeps only the last positive definite tangent and the first
indefinite one); prototype/punch_ellipticity.jl for the state files.

1. Case B (no hardening), h = a/2, a/4, a/8; also a/4 with the two smallest
   hardening moduli. At each output time: lowest 50 eigenpairs of the tangent
   on the free DOFs, shift-invert Lanczos with the existing Cholesky factor,
   generalized against the same norm as the linearized measurement so that the
   eigenvalues zeta are comparable with the stability section.
2. For each mode: r_v (volume-change fraction, definition of the stability
   section) and the localization measure (fraction of the squared L2 norm of
   the divergence held by the k elements with the largest share, k = 1, 3, 10).
3. Second variation along each localized dilatational mode at the converged
   state: energy increase for a finite perturbation of amplitude scaled to the
   element size, compared with that of the softest global mode.

Criterion. A mode with r_v >= 0.1 localized in a few elements among the lowest
modes, with zeta comparable to the linearized values, at converged states means
the modes exist in the nonlinear tangent (necessary condition). None at any
state and level closes the question negatively for the states examined.

## Stage 2. Presence of the modes in the converged fields (punch, Carina and Sierra)

1. Projection of the converged displacement increment between output times onto
   the localized dilatational modes of Stage 1: fraction of the increment's
   energy they carry, per level.
2. Element-wise mismatch between the pointwise volume change J and the projected
   volumetric strain theta at the quadrature points, per element, per level:
   maximum over elements and its location. A spurious mode activated by the
   flow shows as an element-scale mismatch concentrated in a few elements that
   does not decrease under refinement; the punch-edge singularity shows as a
   mismatch that scales with h at the edge only.
3. Jump statistics of the equivalent plastic strain and of the pressure across
   element faces, per level, for the six elements (the pending item of the
   paper), with the composite tetrahedron without stabilization as the control
   that has such modes by construction.

Criterion. Energy fraction and mismatch that decrease under refinement at the
rate of the solution away from the punch edge: no effect on converged solutions.
A mismatch or jump statistic fixed under refinement in elements away from the
edge: the modes affect the solution; quantify by the force and field errors.

## Stage 3. Direct activation test on the meshes where the modes were found

The linearized measurement names the meshes: the perturbed mesh (first random
seed) with h = 1/7, whose localized mode lies below zeta_infinity, and the
unstructured meshes with target edge 1/8 and 1/10.

1. Nonlinear problem on the unit cube with the flow direction of the linearized
   measurement: uniaxial compression with frictionless lateral faces, perfectly
   plastic J2, to a strain that puts every element in flow. Reference solution:
   TET15-P1 on Freudenthal meshes, where the modes are absent, extrapolated.
2. Same problem on the perturbed and unstructured meshes of the linearized
   measurement, at the same levels. Measure: displacement, pressure and eqps
   errors against the reference; the energy fraction of the converged solution
   in the localized modes (Stage 1 machinery on the undeformed tangent, which
   is available in closed form here); the J-theta mismatch of Stage 2.
3. Repeat with the mode seeded: add the localized mode, scaled to the element
   size, to the initial guess of the first plastic step, and record whether
   the converged state retains it (energy fraction before and after).

Criterion. Errors on perturbed and unstructured meshes converging at the rate of
the structured meshes, and a seeded mode that does not survive the solve:
no effect. Otherwise the modes affect converged solutions in a smooth problem
and the paper must say so and give the size of the effect.

## Order, cost, deliverable

Stage 1 first (days: the states and the factor exist for a/2 and a/4; a/8 needs
the sizes checked). Stage 3 is cheap (unit cube) and is run in parallel. Stage 2
runs only if Stage 1 finds modes, except item 3, which is a pending item of the
paper regardless. Deliverable: one paragraph in the verification section and the
corresponding sentence in the abstract and conclusions, replacing "has not been
established" by the finding, with its conditions.
