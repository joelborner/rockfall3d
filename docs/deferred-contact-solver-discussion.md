# Deferred contact solver discussion

Status: parked on 2026-12-03. Continue obstacle implementation; do not change
solver algorithms, convergence acceptance or time integration without a new
explicit request. No replacement solver or recovery policy has been selected.

## Motivation and confirmed findings

- Users should not need to tune numerical parameters to obtain reliable results.
- Known methodology from Schweizer normally continues with the last impulses when
  its contact solver reaches its iteration limit. Aborting on that condition is
  opt-in through a not-converged setting. Few rejected trajectories therefore do not establish better convergence.
- Past solvers use local contact iterations and contact-specific scaling; the
  terrain kernel also tries a direct sticking solution. Currently implemented SOR makes
  one projected update per contact visit. These are different implementations
  within the Gauss-Seidel family, not different physical contact models.
- In the first 100 Gruobenwald release cases: 38 solver failures at the original
  settings; 38 without contact logging; 30 without trees; 53 with alpha 0.5;
  62 with alpha 0.2; 19 with maxiter 50000. Removing trees or changing numerical
  settings changes trajectories, so counts are not matched failure attribution.
- That moving body is a 30 m wooden trunk, approximately 2954 kg, not a compact
  rock. Detailed probes found both near-stagnant body velocities with continuing
  impulse changes and genuinely unresolved contact iterations.
- For five inspected failing trajectories, obstacle detection accounted for
  about 84-90% of measured phase time. This is not an easy-case solver benchmark.
- Detailed diagnostic fixtures and findings were generated under
  `build/diagnostics/forest-study/`; these ignored build artifacts are disposable.

## Options discussed but not approved

1. In-house block NSGS: keep the efficient six-component body-velocity update,
   add small 3x3/5x5 local contact problems and local iterations, and check the
   coupled laws independently. Existing rolling-cone projection, contact
   operators, coefficient handling and workspaces can be reused. No full global
   contact matrix or new external dependency is inherently necessary.
2. Siconos Numerics rolling NSGS: adopt its existing coupled five-component
   solver through an adapter. Less algorithm implementation, but dependency,
   matrix assembly, threading and integrator compatibility work remain.
3. Automatic recovery: residual checks, stronger retries and possibly timestep
   subdivision. This was an unvalidated engineering proposal, not a selected
   published algorithm. Do not introduce it as an agreed change.

The legacy three-component kernel cannot simply be extended with two uncoupled
rolling updates. Normal, sliding and rolling impulses must obey the intended
coupled Acary-Bourrier law. Keep JOR and SOR separate.

## Verification expectations

The user needs an understandable, documented numerical method, not an opaque
custom solver. Retaining a published law and established iteration structure
does not normally require a new numerical-analysis publication. It does require
fixed-point consistency, independently checked contact-law residuals, reference
comparisons, appropriate energy/momentum balance tests and regression coverage.
An impulse-change convergence flag alone is not sufficient. Non-unique impulse
distributions mean reference comparisons should also examine body response and
law residuals rather than demand identical individual impulses.

Performance multipliers discussed in chat (in-house roughly 1-3x, Siconos 2-5x
contact-stage cost on easy cases) were speculative planning allowances, NOT
measurements or bounds. Do not use them as benchmark results or guarantees.

## Method references

- Acary and Bourrier (2021), *Coulomb friction with rolling resistance as a cone
  complementarity problem*: coupled law, cone projection and numerical methods.
  https://doi.org/10.1016/j.euromechsol.2020.104046
- Acary, Bremond and Huber (2018), *On Solving Contact Problems with Coulomb
  Friction: Formulations and Numerical Comparisons*: block NSGS and local solvers,
  especially Section 5.1 / Algorithm 6 in the manuscript.
  https://doi.org/10.1007/978-3-319-75972-2_10
- Jourdan, Alart and Jean (1998), *A Gauss-Seidel like algorithm to solve
  frictional contact problems*: historical Coulomb-contact reference, not the
  five-component rolling extension.
  https://doi.org/10.1016/S0045-7825(97)00137-0

If resumed, first agree on a specific published local method and assess it on
the same frozen contact problems at independently checked accuracy. The user
has not authorised an implementation merely by parking this discussion.
