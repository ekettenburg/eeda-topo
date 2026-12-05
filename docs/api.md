# API

```
TopoRoute.begin(d, u, scope, opts) -> st      prepare (rips the scope, marks hand copper fixed, builds the triangulation); no routing yet
TopoRoute.step(d, st, ms)          -> Float   work for about ms milliseconds, returns progress in 0..1 (>= 1.0 means finished)
TopoRoute.solve(d, u, scope, opts) -> st      blocking: begin + step until done + the second pass the editor makes for what stays open
TopoRoute.init / initFor                       older entry points (the whole board); kept for existing callers
TopoRoute.pfVariantPublic(opts, k)             the k-th portfolio variant of opts
```

`d` is the eeda document, `u` is `{"obs": Obs.create()}`, `scope` is `{"mode": "all" | "unrouted" | "nets" | "conn", "nets": [...], "conn": k}`
(same as `AutoRoute.begin`, see router/docs/api.md). `opts` is a dict; the ones this router reads, besides AutoRoute's:

| key | meaning |
|---|---|
| `classic` | true: do not apply the preset |
| `latePlane`, `through`, `relaxFree`, `negotiate` | the preset's four switches |
| `portfolio` (bool), `pfMax` (int) | race up to `pfMax` further variants while connections stay open |
| `order` | `"short"` connection order for the A* leftover pass |
| `negIters`, `negMs` | negotiated pass limits |
| `untangle`, `viaCost`, `hw` | what the portfolio variants change |
| `drcLog` | print DRC messages as they are found |
| `pfQuality` (`"off"`), `pfQSecs`, `pfSecs` | quality variants after a complete result; time budgets (s) of the quality and open portfolios |
| `noPlaneFanout`, `noPlaneJoin`, `noTidy`, `noLeftRip`, `pfanFine` | switch the plane fan-out / plane join / tidy / leftover rip-up off; pad size counted as fine pitch (0.5 mm) |
| `fixedNames` | set by `begin`; nets whose copper must not be touched |

`EEDA_UW` (environment) scales the unit width used by the planner (default 1.0). The bench reads `EEDA_TOPO_OPTS` (a JSON object merged into
`opts`; note the preset treats `false` as unset, use the `no...` switches), `EEDA_TOPO_LOG=1` (print the router log) and `EEDA_TOPO_DBG=1`
(DRC count after each stage).

The result `st` has `st.get("log")` (list of lines: phase times, portfolio variants, counts).
