# Using eeda-topo from eeda

```
cmm-eda/routers/eeda-topo/     this repository (submodule)
cmm-eda/routers/eeda-router/   the A* router (submodule of the main project; this repository's own router/ link is not used there)
```

`eeda.sh` and the build scripts of the main project add `routers/eeda-router/src` and `routers/eeda-topo/src` to `CMMGUI_PATH` and
`routers/eeda-topo/native/topo.cpp` to `native/extra.txt`; `use TopoRoute;` then resolves as before the split.

Editor flows (same scope API as the A* router; undo step before `begin`, DRC after the last `step`):

| button | call |
|---|---|
| Route all | `TopoRoute.begin(d, u, {"mode": "all"}, params)` |
| Route unrouted | `{"mode": "unrouted"}` |
| Route net / group / selected traces | `{"mode": "nets", "nets": [...]}` |
| Route one connection | `{"mode": "conn", "nets": [net], "conn": k}` |

then `TopoRoute.step(d, st, 12.0)` per frame. Hand routing on the board is kept (`kept` in the bench measures it).
