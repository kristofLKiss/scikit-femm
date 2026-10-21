# Field-independent penetration envelope

## Authorized correction and acceptance

Replace the sensitive EM/mesh fixed-point loop for a newly selected TEAM36
monitor. The accepted v3 Newton attempt stopped after 13.5 s at the mesh-loop
limit. Preserve it and the old monitors as reproducibility options. Physical
laws, FE assembly, phasors, time integration and solver tolerances do not change.

For a diffusion skin-depth estimate, delta=sqrt(2/(omega*mu*sigma)). For the
supported real paper A/B laws mu >= mu0 for every field and permitted T. Over
the existing 0..1200 C conductivity interpolation, sigma >= min(SIGMA_VALUES).
Thus delta_max=sqrt(2/(2*pi*f*mu0*sigma_min)) bounds this local estimate without
field sampling, constitutive inversion or an EM/mesh iteration. At 2000 Hz,
sigma_min=759259.25926 S/m gives delta_max=12.9154661454 mm. This is a bound
on the material skin-depth estimate, not a rigorous error bound for a finite,
nonlinear, axisymmetric induction-heating boundary value problem.

At room T, the tighter paper-A high-field limit mu>=2*mu0 gives 3.4633 mm;
the global bound deliberately covers heating and both A/B laws. The cost is
a cold 25.8309 mm fine radial band in a 30 mm radius billet. Fixed radial cell
sizes remain the owner's existing controls: 0.1 mm fine in the full preset.

## One-way mesh update and geometric hysteresis

Locate the outermost cold front from T, keeping the existing Curie convention.
Allocate [front-2*delta_max, front+delta_max], clipped to [0,R]. Retain the
current grid if every cell intersecting the smaller required band
[front-1.5*delta_max, front+0.5*delta_max] has the requested fine radial size.
The 0.5*delta_max reserve at both edges makes precise edge tracking unnecessary.
At a cold start front=R, so the cold surface is fine. An entirely hot trace
has no cold penetration band. Core/penetration/hot are meshing labels only.

Do not retain an indefinitely overresolved grid: use the density integral of
an expanded allocation [front-2.5*delta_max, front+1.5*delta_max] plus the same
even-count transfinite rounding bound. This allows the same geometric motion
reserve before coarsening. An entirely hot billet returns to the hot policy.

After an accepted thermal step, plan from that T, remesh at most once, transfer
enthalpy and A by the existing operators, and solve the next EM state on the
chosen mesh. There is no same-time mesh/EM fixed point in this mode. Reuse the
existing structured row mesher, exact density chart and material-owned policies.

## Validation plan and reference usage

Test the analytic bound against both paper laws, frequency scaling, field
independence, cold-surface coverage, hot padding, retained-front motion,
large-front movement and hot coarsening. Test the runner's one-update property,
short Newton/thermal energy balance and restart. Reproduce the failed 14 s
transition on a copied checkpoint; then start a separate full 80 s run using
one monitor throughout. Do not relabel old numerical results as the new baseline.

The classical skin-depth equation is also documented in the official
[FEMM 4.2 manual](https://www.femm.info/Archives/doc/manual42.pdf), magnetic
boundary conditions. Only that equation is used; no impedance boundary or
FEMM source is ported. Bounds come from the actual local paper A/B implementation
and unchanged `team36_paper_data.py`. Existing row/trace code and read-only
scikit-fem/Gmsh references remain the geometry and assembly basis.
