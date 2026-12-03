# GUI chat handoff

The following prompt is ready to send to the separate GUI chat. This handoff
does not authorize changes to the simulator or any GUI work in this repository.

---

Implement only the GUI integration for the agreed static-obstacle prototype in
the companion GUI repository. First inspect its existing executable-catalogue
forms, scenario persistence, import/export and staging adapters. Preserve these
workflows; do not replace generated forms with hard-coded model controls. Do not
change the engine, terrain physics, or add forest generation.

## Capability and interface ownership

The engine's interface catalogue gains a top-level `inputs.obstacles` object for
a specialised GUI adapter. Its schema is defined in `interface/obstacle-input.json`
and its file/XML rules in `docs/obstacle-collision.md` in the engine repository.
Read that contract and the real selected executable's `--describe-interface`
response before implementing the adapter; do not invent JSON keys or advertise
support from a fixture, executable name, or saved preference. If the object is
absent, do not offer runnable obstacle inputs. Keep unsupported stored state
available for switching back, but exclude it from current validation/staging/XML.

Keep the existing catalogue-driven forms, capability checks, seed precision,
path staging and scenario round trips intact. Specialised file/table controls
belong in the new adapter; ordinary scalar controls should continue to follow
the parent-defined catalogue contract.

## Control placement

Use the `target` and optional `ui.group` on each `inputs.obstacles.parameters`
entry. Put `tree_sides` (Tree polygon sides) in the **Forest tab**.
Put `grid_cell_size` (Spatial grid size) and `contact_log` (Write obstacle contact
log) together in an **Obstacles** group in **Advanced Options**
(`target=advanced_controls`, `ui.group.id=obstacles`). These are shared scene
settings: do not duplicate them in Forest or Custom Obstacles. Moving a control
does not change its XML attribute on `<obstacles>` or its saved scenario value.

## Forest tab

- Load multiple existing tree-list files. Each file has an enabled checkbox,
  source path, validation feedback and basic statistics (row/tree count, XY
  extent and height/diameter ranges). Show enabled totals separately.
- Accept eight whitespace columns: `X Y height diameter_base diameter_top mu
  energy_threshold restitution`. No header or user IDs. Accept legacy ten-column
  rows only when both trailing drag/ME values are zero; reject unsupported
  nonzero values explicitly.
- Support removing files without disturbing the remaining selections. Disabled
  files stay in editable scenario state but are excluded from run validation,
  staged inputs and emitted XML. Do not generate forests or trees procedurally.

## Custom Obstacles tab

- Load whitespace-separated text lists and allow adding individual convex `.pts`
  files as editable placement/material rows. Support multiple lists and row removal;
  preserve source context for resolving paths before consolidating rows.
- Exactly six whitespace-separated columns, without a header:
  `shape X Y mu energy_threshold restitution`. Double-quote shape paths containing
  spaces; preserve backslashes literally. There are no extra Z, rotation or ID fields.
- Allow editing X/Y placement and material values, with enabled
  checkboxes. Export enabled edited rows as one text list for the run. An empty enabled
  table emits no custom list. Keep disabled rows in saved editor state only.
- Resolve `.pts` paths relative to their source list before staging. Copy enabled
  geometries into the staged run with collision-safe filenames and rewrite
  exported paths relative to the staged list. Standalone list export must likewise
  produce usable paths or copy its geometry dependencies. Quote paths when needed.
- Preserve the PTS local origin: never recenter or rotate a shape. Translate it
  to `(X, Y, bilinear DEM elevation at X/Y)` without roughness. Do not infer a
  bottom/centroid offset. Both tree/custom lists allow blank lines and whole-line
  `#` comments.

## Serialization and physics help

Emit the optional document-level block beside the `<rockfall3d/>` marker, not
inside that self-closing marker:

```xml
<obstacles grid_cell_size="10" tree_sides="32" contact_log="true">
  <trees list="staged-trees-a.txt"/>
  <trees list="staged-trees-b.txt"/>
  <custom list="staged-obstacles.txt"/>
</obstacles>
```

The engine accepts zero or multiple lists of either kind. Import them without
losing rows or provenance; the GUI may consolidate enabled custom rows into one
text list. Emit only enabled, nonempty inputs. When none remain, omit the entire
`<obstacles>` block and remove disabled inputs from staging, including stale
files in a reused staging area. Do not delete original source files. Preserve
unrelated staged inputs and XML owned by other adapters.

Label obstacle `restitution` as **Normal restitution** only, range `[0,1]`.
Obstacle tangential restitution and rolling resistance are fixed at zero;
existing terrain laws and their controls are unchanged. `energy_threshold=0`
means unlimited contact. A positive value in J ignores only this timestep's
contact when incoming total translational plus rotational kinetic energy exceeds
it (strict `>`). It is not accumulated absorption, permanent breakage, J/kg or an
eccentricity-scaled law. Static geometry is shared; trajectories do not damage
or remove it for other runs.

Explain that trees use inscribed 32-sided frustum hulls and midpoint detection is
discrete, including edge/face intersections, but has no CCD/tunnelling guarantee.
Expose contact-log selection according to the agreed catalogue; scene output is
written once to the run's `obstacle_scene.csv` plus geometry copies. Optional
worker files `obstacle_contacts_NNN.csv` aggregate accepted timestep/object
events, including run/object indices, active/ignored status, vector impulse (N s)
and impulse moment about COM (N m s), not forces/torques or user IDs. Consume
the engine's actual output headers rather than guessing them.
Join contact `object_index` to the scene CSV for source-file/row provenance.

## Acceptance checks

Exercise multiple tree files, disabled/remove behavior, custom text-list import,
individual PTS addition, edits and consolidated export. Test DEM-based placement,
non-centred PTS, no implicit rotation/recentering, list-relative paths, duplicate geometry
basenames, quoted paths, and save/reopen. Verify eight-column and valid legacy
rows, invalid legacy values, and normal-only restitution help. Test executable
switching with/without advertised support, no-obstacle omission, stale staging
cleanup and preservation of all existing catalogue forms/staging behavior.
Check the requested control placement: polygon sides in Forest, spatial grid
size and contact logging in Advanced Options / Obstacles, each appearing once.

Use `sample_data/obstacle_demo/{none,trees,custom,all}.xml` from the simulator repo
as portable integration examples after the obstacle-capable engine is available.
Report implementation and checks in the GUI chat. Do not modify the simulator
repository as part of this GUI task.
