# Reference routers

For comparison only; both are GPL and are linked here, not copied.

| path | upstream | use |
|---|---|---|
| `WeaveEngine` | https://github.com/c28ba/WeaveEngine | topology-first router; its sessions are the baselines (`boards/*/weave.ses`) |
| `freerouting` | https://github.com/freerouting/freerouting | the classic autorouter; baselines still to make |

```sh
git submodule update --init --depth 1 reference/WeaveEngine        # ~17 MB
git submodule update --init --depth 1 reference/freerouting        # large (~3 GB with history; --depth 1 is much smaller)
```

Running WeaveEngine for a baseline: `pip install weaveengine numba ...` (see its README), then see the router submodule's docs/testing.md. eeda-topo's own code does not
include any of it: `ExtRoute.cmm` only starts it as a process and reads its Specctra session.
