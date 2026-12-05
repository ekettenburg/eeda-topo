# TODO (eeda-topo)

Scores come from `scripts/run-parallel.sh`; put a dated line in docs/results.md when a number changes.

## Quality (score)
- [ ] latest: mean 94.8 (docs/results.md, 2026-12-05): coldfire 2 open (352 vias), hackrf-one 2 open (636 vias), lily58-pro (52 vias) and pic (0 vias) complete with bonus; counts include plane joins
- [ ] coldfire: MCU pads blocked once their neighbours fan out: rip up the neighbours around a blocked pad and renegotiate; WeaveEngine completes 313/313 (189 vias, 62 plane pads unjoined)
- [ ] hackrf-one: 3-6 open (run-to-run variance from time limits) (DBGEN signal + plane joins), DRC 0; 1172 s with the portfolio (limit 1800); WeaveEngine completes 545/545
- [x] vias: lily58-pro 52 vs WeaveEngine 95 (quality portfolio)
- [ ] vias; coldfire ~181 vs 189 (fine); hackrf ~380 reference
- [ ] hand-routed baselines (originals from the upstream projects) so the bonus compares with hand routing
- [ ] Freerouting baselines (reference/freerouting, needs a JDK)

## Weave gaps still open (global task list #27, #28, #32-#34, #36, #38)
- [ ] realisation: taut traces mostly hit other taut traces (inconsistent realisation); disc repair rescues few: an exact funnel / layer-wide pull like Weave's
- [ ] nudgeParts (opt-in): moved nothing on coldfire in 654 s; needs smarter candidates (move away from the blocker, not 8 fixed angles)
- [ ] realisation: exit windows, relax kernel, acute-angle repair, ends merge, teardrops
- [ ] dynamic via sites (create/delete/flip with undo log) instead of the reserved sites
- [ ] slide vias / straighten via positions after routing
- [ ] fan-out join by cost after routing; plane nets as negotiated pour joins (skeletons, give way / make way)
- [ ] Phase 1 candidate lookahead beyond overflow/severed barrier terms
- [ ] speed: topo search, planner and realisation (hackrf 86 s now vs Weave's 686 s: fine, but the interactive case wants ms)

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
