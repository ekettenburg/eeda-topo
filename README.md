# eeda-topo

The **topological router** of [eeda](https://github.com/ekettenburg/cmm-eda) (CC0, written in [cmm](https://github.com/ekettenburg/cmm)).
Every layer's free copper space is triangulated; each connection is planned as a layer plus a sequence of triangle gates with a consistent
wire order, negotiated with rip-up, then realised as taut traces. What does not fit is handed to the negotiated A* router in
[eeda-router](https://github.com/ekettenburg/eeda-router), which is included here as the `router/` submodule.

It runs **standalone** (a bench that routes a board file and prints a 0-100 score) and is built to be **included by eeda** (route all,
route unrouted, route a net or group, route one connection, on boards that already carry hand routing).

```
git clone https://github.com/ekettenburg/eeda-topo && cd eeda-topo
git submodule update --init router            # the A* router (no --recursive; reference/ is optional, see below)
export CMM_GUI=/path/to/cmm-gui EEDA_CORE=/path/to/cmm-eda     # defaults: ../cmm-gui, ../cmm-eda
scripts/build.sh                              # build/bench
build/bench boards/pic-programmer/pic-programmer.kicad_pcb     # one board, prints RESULT {...}
scripts/run-parallel.sh                       # every board on every core, score table
tests/smoke.sh                                # pic-programmer in all five modes
```

| | |
|---|---|
| `src/TopoRoute.cmm` | the router: build, plan (Phase 1 candidates, ICM selection, regret order), detail, repair rounds, portfolio, scope API |
| `src/Topo.cmm`, `native/topo.cpp` | constrained Delaunay triangulation per layer, gates, taut traces (native) |
| `router/` | submodule: eeda-router (A* router, `Score`, `SesIn`, scripts); `Score`, the bench CLI and the runner are shared |
| `Bench.cmm` | standalone bench (`--mode`, `--classic`, `--portfolio N`, `--astar`) |
| `boards/` | pic-programmer, lily58-pro, coldfire, hackrf-one with `weave.ses` and `baseline.json` |
| `reference/` | WeaveEngine and freerouting sources as submodules, **reading material only** (nothing builds from them) |
| `docs/` | architecture, api, scoring, testing, integration, results |
| `TODO.md` | what is next |

Scoring, partial-board modes and the parallel runner are the same as in eeda-router; see [docs/scoring.md](docs/scoring.md) and
[docs/testing.md](docs/testing.md). References: `git submodule update --init reference/WeaveEngine reference/freerouting`.

Licence: CC0 (see LICENSE). The test boards keep their own licences (boards/README.md, boards/LICENSES).
