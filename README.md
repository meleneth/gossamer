# Gossamer

Deterministic position-based cloth fitting and simulation in Ruby. Gossamer
owns cloth geometry, generic pattern compilation and constraints, not anatomy,
fashion-specific recipes or rendering.

## First slice

- Immutable triangulated rest mesh and stable constraint ordering.
- Separate initial positions and rest lengths, fixed pins, explicit SI units.
- XPBD distance constraints for stretch and optional shear; signed dihedral
  bending with analytic gradients and authored rest angles (legacy distance
  bending remains available with `bend_model: :distance`).
- Independent warp, weft and shear Green strain constraints in material coordinates.
- Optional area-lumped mass from fabric areal density and paired sewing vertices.
- Fixed-step dynamics and bounded quasistatic relaxation.
- Static plane, sphere, capsule and closed oriented triangle mesh colliders.
- Triangle BVH closest point and angle-weighted pseudonormal signed distance.
- Barycentric vertex, edge and triangle-interior contact samples, clearance,
  dynamic positional friction, residual diagnostics, OBJ output and JSON replay state.

```sh
bundle install
bundle exec rspec
bundle exec ruby examples/drape.rb
```

```ruby
require "gossamer"

cloth = Gossamer::Mesh.new(vertices: garment_vertices, triangles: garment_triangles)
body = Gossamer::Mesh.new(vertices: body_vertices, triangles: body_triangles)
collider = Gossamer::Collision::TriangleMesh.new(mesh: body)

solver = Gossamer.simulation(
  mesh: cloth,
  positions: initial_fitted_positions,
  pins: waistband_targets, # Hash of vertex index => world-space position
  colliders: [collider],
  timestep: 1.0/120,
  iterations: 16,
  clearance: 0.003,
  surface_resolution: 2,
  friction: 0.25,
  continuous: true, # opt-in for dynamic steps
  stretch_compliance: 1e-7,
  bend_compliance: 0.001
)
solver.relax(20)
solver.diagnostics
solver.mesh
```

Dynamic simulation is opt-in via `step(n)`; `relax(n)` does not integrate
gravity or retain momentum. Each pass has the configured fixed number of
iterations and resets XPBD multipliers. There is no hidden tolerance-based
loop. Restore a JSON snapshot into the same configured solver; the snapshot
validates rest topology and pin positions, not every configuration value.
Determinism is for the same runtime, floating-point environment, parameters,
ordered colliders and inputs, not a cross-platform bitwise guarantee.

XPBD reference: Macklin, Müller and Chentanez, *XPBD: Position-Based
Simulation of Compliant Constrained Dynamics*, 2016,
https://doi.org/10.1145/2994258.2994272.

## Fabric charts and sewing

Supply one material coordinate per vertex. Duplicate vertices at chart
boundaries and sew them with index pairs; the solver preserves topology.
Warp and weft are the two material axes, not world-space axes. A fabric
chart replaces default isotropic edge stretch, while explicit extra shear
links remain optional. Each scalar strain uses independent compliance,
scaled by inverse rest triangle area; values are calibration parameters,
not measured fabric properties. Nonorthogonal rest tangents are supported.

```ruby
fabric = Gossamer::Fabric.new(
  uv: garment_uv,
  warp_compliance: 1e-8,
  weft_compliance: 5e-8,
  shear_compliance: 1e-6
)
solver = Gossamer.simulation(
  mesh: garment, fabric: fabric,
  areal_density: 0.14, # kg/m²; replaces uniform mass per vertex
  seams: [[12, 48], [13, 49]],
  seam_compliance: 0.0
)
solver.relax(20)
```

Sewing enforces coincident vertices via three Cartesian constraints.
It does not weld topology or automatically pair
unequal-length panel edges. Seam error is measured in metres, fabric
strain is dimensionless, and dihedral error is in radians.

## Self-contact and seam hinges

Opt in to two-sided vertex/triangle self-contact with
`self_collision: 0.003` (metres of separation). Each iteration rebuilds a
sweep-and-prune broad phase, excludes one-ring and sewn-equivalent neighbours,
and distributes contact correction using barycentric inverse mass. This works
between disconnected panels in the same solver as well as folded cloth.
Diagnostics report candidate counts, residual contacts and immovable contacts.

Use `seam_hinges: [[[12,13],[48,49],0.0]]` to prescribe a signed rest angle
in radians across paired boundary edges, with `seam_bend_compliance:`
independent of ordinary bending. The edges must already be joined by seam
pairs. Their virtual shared edge is averaged from corresponding endpoints;
analytic angular gradients are distributed to all six physical vertices.
Initial assembled geometry must have a nondegenerate virtual hinge.

## Pattern compiler

A named polygon is a measured flat panel. Boundary chains name stitching
lines and attachments. Deterministic ear clipping supports simple concave
polygons, and conforming midpoint refinement provides interior particles.
The assembled positions are independent of the flat rest mesh. Grain angles
are in radians, with zero aligned to the flat x axis.

```ruby
outline = {a: [0,0], b: [0.3,0], c: [0.3,0.5], d: [0,0.5]}
pattern = Gossamer::Pattern.define do
  refine 2
  panel :left, outline: outline, grain: Math::PI/4 do
    edge :join, :b, :c
    edge :top, :c, :d
  end
  panel :right, outline: outline, origin: [0.3,0,0] do
    edge :join, :a, :d
  end
  sew :centre, [:left,:join], [:right,:join], angle: 0.0
  attach :left, :top
end
solver = pattern.simulation(
  fabric: pattern.fabric(warp_compliance: 1e-8,
    weft_compliance: 5e-8, shear_compliance: 1e-6),
  areal_density: 0.14
)
solver.relax(10)
```

Panels support an orthonormal placement frame or a trusted Ruby
`place { |x,y| [world_x,world_y,world_z] }` map. Named seam chains
must have equal vertex counts; physical lengths may differ, but the solver
does not guarantee attractive gathering. Use `reverse: true` when chain
directions differ. An optional signed `angle:` creates seam hinges.
Attachments pin the selected initial edge positions. The compiler retains
panel ranges, named edge indices, seam correspondence and material coordinates.

Run `bundle exec ruby examples/fitted_skirt.rb` for a two-panel bias-cut
skirt fitted around a capsule proxy. It emits flat, assembled and relaxed
OBJ meshes and residual diagnostics. These are test fixtures, not a finished
fashion asset. The flat OBJ stores each panel in its local flat chart, so
panels can overlap in that export.

## Limits

This is a first solver, not a production cloth engine. Collision is discrete
sample-versus-static-collider projection. The fixed barycentric lattice can
miss small features between samples. Optional swept point tests during dynamic
prediction and internal constraint motion use conservative signed-distance
interval traversal, with a bounded query budget and explicit status counts.
They require a valid 1-Lipschitz signed distance and can conservatively block
near-tangent motion. They do not sweep contact corrections themselves or
provide exhaustive triangle CCD. Self-contact is discrete vertex/triangle proximity, not edge/edge or swept
self-collision; it can miss crossings and cannot recover the original side
after tunneling. No dynamic colliders, curved pattern boundaries, holes, adaptive remeshing, calibrated
constitutive fabric models, or independent multi-garment solvers yet.
Mesh colliders require closed, outward-oriented, non-self-intersecting
manifold inputs; validation checks edge incidence and global signed volume
but does not prove all of these conditions. Diagnostics retain legacy vertex
metrics and add per-kind sample counts, maximum sample penetration and
immovable sample penetration. They do not prove collision-free surfaces.
Resolution 1 samples only vertices; the default 2 adds edge midpoints and
face centroids. Higher values up to 16 refine the fixed lattice at quadratic
cost per face. Friction defaults to zero; when enabled, each dynamic contact
projection applies a Coulomb-style positional approximation capped by its
normal correction. Static relaxation ignores friction and sweeps. Bending
errors are in radians for the dihedral model; undefined collapsed hinges are
reported separately. Legacy distance errors remain in metres. Pins are authoritative
and may be reported as penetrating. No claim that example compliance values
correspond to measured fabric properties.

Siren integration should consume a body collider and independently authored
rest garment plus fitted initial positions, then use the solved mesh for
rendering. Siren's current independent fitted surfaces may need topology
repair and a collision proxy before use. No GitHub Actions.

### Solver investigation

Set `trace_iterations: 1` (0..64) to capture residuals and largest vertex
movement after each consecutive constraint family, self-contact, sweep and
body contact. `solver.stage_trace` returns detached diagnostic snapshots.
The ordinary projection sequence is preserved. Tracing is expensive and off
by default. Diagnostics also identify the worst constraint's vertex indices
and RMS residual for each family. Restoring a snapshot clears the trace.

### Permanently sewn garments

Use `seam_mode: :welded` for exact zero-compliance seams. The default
`:constraint` retains independent particles for compliant sewing. Welded
mode merges the mechanical degrees of freedom of each connected seam group,
combines particle masses, propagates pins, and preserves the original panel
indices and UV charts for material mechanics and export. Initial unpinned
positions are mass-weighted if separated. Conflicting pin targets and welds
that collapse a triangle or internal hinge are rejected. Explicit seam hinges
sum aliased gradients before computing effective mass. Snapshots validate
welded positions and velocities. Duplicate contact samples may still be
visited; this is not a remeshing or contact deduplication operation.

### Safeguarded offline fabric relaxation

Use `fabric_solver: :energy` for static relaxation of a fabric chart with
strictly positive finite compliance. This replaces only the fabric XPBD
stage with a global weighted Green-strain energy descent. Each residual is
weighted by reciprocal area-scaled compliance, normalized by a common
positive constant. Gradients from sewn aliases are accumulated before a
positive diagonal Gauss-Newton preconditioner is applied. An Armijo line
search accepts only energy-reducing steps, with a fixed trial budget and
rollback on rejection. Pins and welded seams remain exact. The remaining
bending and contact stages can still increase fabric energy; the guarantee
applies to the fabric stage alone. Diagnostics expose current energy and
last projection status, trial count and accepted step scale. This is not
an equilibrium or convergence guarantee for the whole garment. Dynamic
integration and zero-compliance fabric are intentionally unsupported in
this mode; default XPBD behavior is unchanged.

### Gravity-loaded static energy

The energy solver optionally accepts `static_gravity: true` and
`coupled_bending: true`. The line search then includes gravitational potential
(-sum m g dot x) and positive-compliance angular bending penalties, with all
terms normalized by the same positive fabric compliance scale. Mass is the
sum of authored contributions, including welded vertices. In this mode the
separate angular projections are skipped. `objective_energy` reports strain,
bending, gravitational potential, total and scale (divide by scale for the
unscaled objective). `fabric_energy.value` remains strain-only; the last
projection reports the objective actually accepted. Absolute potential uses
world origin and may be negative. Contact remains a separate hard projection
and can increase the objective. Optional `static_friction: true` applies the
existing positional Coulomb approximation relative to the beginning of each
static iteration; damping remains dynamic-only. No equilibrium or continuous
collision guarantee is claimed. All three switches default to false.
