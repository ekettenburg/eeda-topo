# TODO (eeda-topo)

Scores come from `scripts/run-parallel.sh`; put a dated line in docs/results.md when a number changes.

## Quality (score)
- [ ] latest: mean 96.2 / 94.9 over two runs (docs/results.md, 2026-12-05 evening): coldfire 0 / 1 open, hackrf-one 2 / 1 open; make the last connection reliable, lily58-pro (52 vias) and pic (0 vias) complete with bonus; counts include plane joins
- [ ] coldfire: MCU pads blocked once their neighbours fan out: rip up the neighbours around a blocked pad and renegotiate; WeaveEngine completes 313/313 (189 vias, 62 plane pads unjoined)
- [ ] hackrf-one: 3-6 open (run-to-run variance from time limits) (DBGEN signal + plane joins), DRC 0; 1172 s with the portfolio (limit 1800); WeaveEngine completes 545/545
- [x] vias: lily58-pro 52 vs WeaveEngine 95 (quality portfolio)
- [ ] vias; coldfire ~181 vs 189 (fine); hackrf ~380 reference
- [ ] hand-routed baselines (originals from the upstream projects) so the bonus compares with hand routing
- [ ] Freerouting baselines (reference/freerouting, needs a JDK)

## WeaveEngine features not built yet (reference/WeaveEngine/docs/design.md, section numbers in brackets)
Ordered by expected effect on open connections. What we already have: planar map with gates and capacity, slot-aware A*
with relaxed search and blocking sets, Phase 1 (K candidates, crossings, demand, severed barriers, ICM, regret order),
reserved via sites, untangle (only in portfolio variant 3), exit windows, per-trace disc repair against committed copper,
rip-up and reroute judged after the ripped copper is rerouted, plane fan-out after/before routing, portfolio variants.

Realisation (the biggest gap: most failed taut traces hit other taut traces, see the "first hits" log)
- [ ] **pull a whole layer's traces tight together** (13.1/13.2; tried 2026-12-05 as `layerPull` with discs at the other trace's nearest point: conflicts went up each round, off; next try: Weave's rule, the discs the other trace is pulled against on its far side): realise every wire of a layer from the topology in one pass,
  DRC-check the layer, give each offending trace the discs the other trace was pulled against at that spot, pull the layer
  again (up to 4 times) and keep the best. Today each trace is pulled alone against the copper committed before it, in commit
  order, so neighbours disagree, and a failed trace falls to the A* corridor / A* router instead of staying topological
- [x] exact funnel through the gate windows, corners as arcs, chords wrapped round the discs they cut (done 2026-12-05, default; coldfire complete). Still open from 13.1: two strings that touch discs of either side, U-turns
- [ ] discs where a foreign wire leaves its pad (13.1), with the second and third pull once those points are known
- [ ] trace ends that press against a pad-edge corner hop to the next edge round the pad (`terminals.straighten`, up to 8 rounds)
- [ ] what is still wrong after repair goes back to topological rip-up (gates marked, history added), not to the A* router (13.2)
- [ ] keep a wire's discs and first pull between runs until a gate of its own changes (13.1 "kept from one run to the next": ~4x
  fewer disc computations)
- [ ] only copper holds a trace off: no disc at a sleeping via site or at an own-net via it passes (13.1)

Vias and layers
- [ ] **dynamic via sites in the map** (12.2): create a site in the middle cell of a triangle (6 triangles, spokes carry the
  wires in order), Delaunay flips round it (`legalise`), delete by ear-cutting with slots, undo log / journal for snapshots.
  Today vias go to sites reserved before routing (`reserveSites`)
- [ ] **multi-layer search chain** (12.3, 8.6): one search per layer seeded from every legal via point the previous one
  reached (cost so far + via cost), reach per triangle, bound; more vias tried after a way is found (fewest vias is often a
  long way round); `max_vias`
- [ ] vias where a trace would do (13.2a): via worth (the track it takes away), replan each connection with fewest vias
  first, compare by copper added, repeat up to 3 times; settle again after repair
- [ ] sliding vias (13.3): step each via toward the line between its traces' corners while gates stay legal (blinkSP1: copper -4 %,
  no new violations)
- [ ] layer choice as a whole-board question (12.6): Phase 1 also gets one "underneath" way per other layer (via near each
  end), and the crossing table picks the layer per connection. Today Phase 1 candidates are single-layer

Rip-up and negotiation
- [ ] full Phase 3 (10): pres_fac x1.5 per round from 0.5, hist += overflow, rip every wire on an over-full gate plus the
  blocking sets of unrouted ones, rebuild the barrier union-find, reroute in regret order, keep the best state. Our repair
  rounds `demote` one connection at a time; ripReroute works on the A* copper, not the topology
- [ ] Phase 4 topology refinement (10): try other homotopy classes per net, keep if the realised board length drops
- [ ] untangle on by default (11a), judged only on the nets involved (cheap); now only in portfolio variant 3

Multi-pin nets and own-net copper (11)
- [ ] **riding**: a run of same-net wires on a gate counts as one wire (the widest); in the search a place beside a wire of
  its own net costs no room and 5 % of length; the A* estimate knows of the ride (else riding is only found on the direct way)
- [ ] refinement judged by copper added, not length (a route that joins its net's trace is longer but adds less)
- [ ] nets as trees grown from their own copper instead of fixed MST pad pairs

Pours (11.2, 11.3)
- [ ] pour skeletons: a wire as wide as the pour's minimum width, at the zone clearance, joining the pour's pads on its layer,
  negotiated like any wire (gives way to signals, then fan-out takes its pad), so no trace cuts the pour into islands
- [ ] fan-out after routing like Weave: 24 rays out to 2 mm, a via of the net within 1 mm shared, a short trace with no via when the
  plane on the pad's own layer stops short, fixed own-net copper counts as joined; prefer joins that are not sharper (13.3b)

Looks (not scored, but the boards are judged by eye)
- [ ] acute-angle repair where one net's copper meets (13.3b), traces riding into a pad drawn as one (13.3c), teardrops
  (14), straight pad exits (14)

Other
- [ ] nudgeParts (opt-in, ours): moved nothing on coldfire in 654 s; needs smarter candidates (move away from the blocker, not
  8 fixed angles), and a shorter cap
- [ ] speed: topo search, planner and realisation (the interactive case wants ms)

## Router / editor
- [ ] `conn` mode: a specific pad pair instead of the k-th open connection
- [ ] group routing: order and length-match the nets of a selection together
- [ ] region routing (selection rectangle): triangulate only the region plus a margin
- [ ] incremental triangulation: update the triangles after one trace instead of a rebuild (interactive single trace under 100 ms)
- [ ] memory: portfolio on hackrf-one peaks at ~5 GB (run with -j 2 on 16 GB)

## Infrastructure
- [ ] CI: `tests/smoke.sh`, then `run-parallel.sh --min` on the small boards
- [ ] Windows scripts next to the shell scripts
- [ ] pin the eeda core commit the baselines were made with
- [ ] more boards (6+ layers, differential pairs/length groups, keep-out heavy outline)
