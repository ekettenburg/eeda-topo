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
   taut with the native `mlTrace`: the shortest path through each gate's window (the part of the gate left after what the wire owes each end,
   wires nested inside included) by the funnel algorithm, each run of corners round one vertex drawn as an arc on tangents, and any straight run
   that cuts the disc of a vertex it passes wrapped round it (WeaveEngine 13.1). `EEDA_FUNNEL=1`/`EEDA_NOFUNNEL` bring back the old relaxation.
4. **repair rounds**: connections that failed detail, or conflicted, are ripped and replanned with `demote` (the connection gives way: it
   may go to another layer, or later) up to `repMax()` rounds; vias go to reserved sites (`reserveSites`).
5. **leftover**: what still does not fit goes to the A* router from `router/`, connection by connection; what that leaves open gets a rip-up
   and re-route on this board (`AutoRoute.ripup`) before the negotiated A* (PathFinder style), which may otherwise replace the whole result
   by a from-scratch A* routing with many more vias; then AutoRoute's own finish (prune, taper, stitch) runs.
6. **plane fan-out / plane join** (`planeFanout`, `planeJoin`): with `latePlane`, the fine-pitch pads (≤ 0.5 mm) of pour nets whose pour
   is on another layer get their escape via *before* any signal is routed (along the pad's axis, inward first; else a dog-leg: out along the axis, then to a via off the line), since a fine-pitch row
   has no room left once the signals fan out; after the A* finish, pour pads the stitch could not join are routed pad-to-pad with the A*
   router and the pours are refilled.
7. **tidy**: collinear runs of A* staircases are merged. The core's connectivity (`Sync.retag`, `Rats`) tests a track end against a pad's
   bounding *rectangle*, also for round pads, so a staircase vertex that passes the corner of a round pad of another net (legally) would
   rename the whole route to that net (DRC errors, false joins). Merging removes those vertices; Sync then names the copper right.
8. **portfolio** (Weave's variants): the board is restored and routed again with the next variant of the settings, and the best result is
   kept. While connections stay open: `pfVariant` (via cost 12, then planes with the signals, ...), by `(open*1e6 + drc*1e4 + ...)` (an open pour pad counts as an open signal).
   When the first variant routes every signal, *quality* variants follow (`pfQVariant`: via cost 20/40, Phase 1, ...) and the best by
   `drc*1e4 + 1000*(ln(vias+1) + ln(length))` is kept, i.e. vias and length weighed relative to each other as the score weighs them, a DRC
   message worse than any of them. Both stop when the next variant would not end within the budget (`pfSecs` 1300 s open, `pfQSecs` 600 s
   quality). Each variant starts from a clean state: keys a finished variant set (`tRepairing`, `tNet`, `tP1`, `negAlt`, ...) are cleared.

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
