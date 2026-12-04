# Architecture of the topological router

`TopoRoute.solve/begin/step` (src/TopoRoute.cmm) drives everything; one `step(d, st, ms)` call does about `ms` milliseconds of work and
returns progress 0..1 so the editor stays responsive. `Topo` (src/Topo.cmm, native/topo.cpp) is the geometry kernel.

## Phases

1. **build**: the board is turned into one constrained Delaunay triangulation per copper layer. Obstacles are pads, existing tracks,
   vias, keepouts and the board edge, grown by clearance; the free triangles are the routing space. Edges between triangles are *gates*
   with a capacity (width of the opening minus the copper already through it).
2. **plan**: for every open connection a path of gates is searched per layer (relaxed searches that may bend hard rules, then
   negotiated); a connection records gate order so that wires through a gate cannot cross (planar, wire order consistent).
   * *Phase 1 (Weave's global stage)*: for each connection K penalised candidate routes per layer are generated without committing them,
     scored (length, crossings with other candidates' gate paths, demand overflow, severed barriers); an iterated-conditional-modes
     selection picks one candidate per connection with restarts; the winners are committed in **regret order** (the connection that
     loses most from being late goes first).
   * `DETFIRST`: connections whose best candidate has no conflict are committed first, deterministically, before the contested ones.
3. **detail**: each planned corridor is realised by the exact-clearance A* restricted to that corridor (one layer, no vias), then pulled
   taut with the native `mlTrace` (rubber band around obstacle corners, with clearance).
4. **repair rounds**: connections that failed detail, or conflicted, are ripped and replanned with `demote` (the connection gives way: it
   may go to another layer, or later) up to `repMax()` rounds; vias go to reserved sites (`reserveSites`).
5. **leftover**: what still does not fit goes to the negotiated A* router (PathFinder style, vias allowed) from `router/`; then
   AutoRoute's own finish (prune, taper, stitch) runs.
6. **portfolio** (Weave's variants): while connections stay open the board is restored and routed again with the next variant of the
   settings (`pfVariant`: untangle, planes after signals, dearer via, wider search); the best result by
   `(open signals*1e6 + open plane*1e5 + 3*vias + length)` is kept.

## Settings preset

Unless `classic: true`, `preset` turns on `latePlane` (pour nets are joined after the signals), `through` (a connection may start from any
pad already joined to its net), `relaxFree` and `negotiate`. `--classic` on the bench switches the preset off, for A/B tests.
The `topo0` engine of the old KiBench had taut traces disabled; do not use it for comparisons (it is gone here).

## Partial boards

`begin(d, u, scope, opts)` rips what the scope says (`AutoRoute.ripScope`), marks every net that keeps copper as *fixed*
(`opts.fixedNames`, so prune/rip-up never touches hand routing) and builds the triangulation with the remaining copper as obstacles.
Because the planner works on free space, copper that exists is respected for free; no mode needs a special code path.

## Dependencies

* `router/src` (submodule): `AutoRoute`, `Route`, `ExtRoute`, `SesIn`, `Score`.
* eeda core (`core/` link, `EEDA_CORE`): `Doc`, `Net`, `Geo`, `Drc`, `Obs`, `Rats`, `Sync`, `Zones`, `Shove`, `Edit`, `Hm`, `Mx`, `Host`, `Colors`, `DsnOut`, `Setup`.
