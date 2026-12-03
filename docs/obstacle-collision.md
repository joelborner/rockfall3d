# Static obstacle collision prototype

Solver robustness options are parked separately in
[Deferred contact solver discussion](deferred-contact-solver-discussion.md).

This is the agreed engine/GUI contract, not a claim that every current executable
implements it. Query the selected executable's interface catalogue before use.
Forest generation, GUI implementation and continuous collision detection are
outside this prototype.

## Scenario inputs

Use an optional document-level block beside the existing configuration elements
(the self-closing `<rockfall3d/>` marker is not a containing root):

```xml
<obstacles grid_cell_size="10" tree_sides="32" contact_log="true">
  <trees list="trees.txt"/>
  <custom list="obstacles.txt"/>
</obstacles>
```

There may be zero or multiple lists of either kind, in any combination. List
paths resolve relative to the scenario XML. Omit the entire block when no inputs
are enabled. No input format requires or introduces user IDs. Use metres, seconds,
kilograms and joules; restitution and friction coefficients are dimensionless.

GUI placement: tree polygon sides belongs in Forest. Spatial grid size and
contact logging belong in an Obstacles group in Advanced Options. Their XML
attributes remain on the shared `<obstacles>` block.

### Trees

Each whitespace-separated data row has exactly eight columns, without a header:

```text
X Y height diameter_base diameter_top mu energy_threshold restitution
15.6 15 5 0.6 0.2 0.5 0 0
```

The upright trunk base is at terrain elevation at X/Y; the two diameters describe
a tapered frustum of the given height. The eight-column format is preferred.
Legacy ten-column rows are accepted only if both final drag/ME columns are zero;
nonzero values are unsupported, not silently ignored. There are no ID columns.

### Custom convex obstacles

Like the tree list, this is a whitespace-separated text file without a header.
Each data row has exactly six columns, in this order:

```text
shape X Y mu energy_threshold restitution
wall.pts 30 30 0.5 0 0
"shapes/wall one.pts" 40 30 0.5 0 0
```

`shape` names a convex `.pts` point cloud, resolved relative to its list file,
not the scenario or process working directory. Put paths containing spaces in
double quotes. Backslashes are literal, including in quoted Windows paths.
Both list formats allow blank lines and whole-line comments starting with `#`.

PTS rows are local `x y z` coordinates. Place the PTS local origin at
`(X, Y, DEM elevation at X/Y)`, using the bilinear DEM without roughness.
The geometry is used as supplied: no rotation, recentering, or automatic
bottom/centroid offset. There are no additional placement parameters or ID columns.

## Contact law and lifetime

- `restitution` is **normal restitution only**, in `[0,1]`. Obstacle tangential
  restitution and rolling resistance are both zero. Terrain laws, including
  their own restitution, friction and rolling settings, remain unchanged.
- `energy_threshold = 0` means unlimited contact eligibility. For a positive
  threshold, compare the incoming rock's total kinetic energy in J:
  `E_in = 0.5*m*|v|^2 + 0.5*omega_body^T*I_body*omega_body`.
  If and only if `E_in > energy_threshold`, ignore that obstacle contact for
  this timestep. Equality remains active. Use the incoming, pre-contact-solve
  energy, not a value modified by earlier contacts in the solver sweep.
- This is not accumulated absorption, permanent breakage, specific energy in
  J/kg, or an eccentricity-adjusted threshold. No eccentricity factor applies.
  Evaluate eligibility again at subsequent timesteps.
- The immutable static scene is shared across trajectory workers. Each
  trajectory has independent contact/solver state; neither one trajectory nor
  an ignored contact changes obstacles for later trajectories.

## Detection and solve

Use compiled, double-precision Bullet collision geometry, not Bullet dynamics.
Prebuild each parametric tree as an inscribed 32-sided frustum ring convex hull
for `tree_sides="32"`. Shape margins are zero. Keep the terrain detector unchanged;
use a static 2D grid for tree candidates and bounding-box checks for the small
custom-obstacle set.

Detect at the discrete midpoint pose. Include edge/face intersections, not just
rock vertices inside an obstacle. Obtain raw narrow-phase contacts before
Bullet's four-point persistent-manifold reduction. Solve all active terrain and
obstacle contacts together using rockfall3d's own SOR/JOR solver and per-contact
laws. This is not CCD: thin obstacles or large timesteps can still tunnel.

More simultaneous contacts can require a smaller JOR relaxation `alpha` than
a terrain-only case. Non-convergence remains an explicit trajectory failure;
the prototype does not silently accept an unconverged solve.

Obstacle-free scenarios keep the existing terrain-only detector and solver
specializations. No Bullet query or per-contact material array is used there.

## Outputs

Write the static scene once per batch to `output/obstacle_scene.csv` (under the
configured output directory), with scene geometry copies sufficient for replay
without the original input files. Preserve provenance through source-file and
source-row identifiers; these are derived identifiers, not user-supplied IDs.

With `contact_log="true"`, write worker-local
`obstacle_contacts_NNN.csv`. Record one aggregate per accepted timestep and
obstacle object, associated with its trajectory through `run_index` and with
its scene row through `object_index`. Join the latter to `obstacle_scene.csv`
for source file/row provenance. Include
active/ignored status, vector impulse in N s, and vector impulse moment about the
rock COM in N m s. Sum contact contributions for that object; do not mistake
impulse for force or impulse moment for torque. Ignored contacts apply no impulse.
Do not log trial/rejected steps or separate solver iterations as accepted events.
Exact CSV headers belong to the engine output contract, not this prose.

## Portable demo

`sample_data/obstacle_demo/` contains four standalone scenario fragments:

| File | Enabled obstacles | Output directory |
| --- | --- | --- |
| `none.xml` | None; no obstacles block | `output/none` |
| `trees.xml` | `trees.txt` | `output/trees` |
| `custom.xml` | `obstacles.txt` | `output/custom` |
| `all.xml` | Both lists | `output/all` |

Run an obstacle-capable executable with a scenario path, for example from the
repository root:

```powershell
.\build\windows-release\Release\rockfall3d.exe sample_data\obstacle_demo\all.xml
```

The 80-by-80 ASCII DEM has 1 m spacing, local origin `(0,0)` and elevation zero;
its `.asc` loader needs no GDAL. `cube.pts` is a 1 m cube of density 2500 kg/m3
(mass 2500 kg). Release rows `(15,15,0,3)` and `(30,30,0,3)` use 3 m clearance
above terrain with the identity orientation, not absolute COM elevation 3 m.

The trunk is offset to `(15.6,15)`, height 5 m, base/top diameters 0.6/0.2 m;
the release is not on its axis. Close trunk contact can occur immediately because
the trunk extends above the release. This is not a
guaranteed-clearance or exact-contact-count fixture. The slab is centred at
`(30,30)`, extends 4 m by 4 m, and spans absolute z=0 to z=1. Its deliberately
non-centred local z coordinates demonstrate that PTS geometry is not recentered.
The second cube falls onto its elevated top in custom/all scenarios.

All scenarios specify release seed 12345 and one orientation per release, so
the initial quaternion is identity and the orientation seed is unused. They use zero
normal/tangential terrain restitution, zero obstacle normal restitution, SOR
alpha 0.7, maxiter 10000 and at most 2 s. Text trajectories include time, position,
quaternion, velocities and translational/rotational/total kinetic energy. No
generated output is supplied. Compare none/trees/custom/all after the engine
is built; these are smoke examples, not a tunnelling guarantee.
