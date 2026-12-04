# Testing

Same harness as eeda-router (the runner, `report.py` and `smoke.sh` live in `router/` and are called through the wrappers here with this
repository's build via `EEDA_ENV`).

```
scripts/build.sh                       build/bench
scripts/run-parallel.sh                all boards, as many at once as there are cores
scripts/run-parallel.sh -j 2 -m all -m unrouted -b pic-programmer -b lily58-pro -- --portfolio 0
scripts/run-parallel.sh --min 90       exit 1 if the mean score is below 90
tests/smoke.sh                         pic-programmer in all, unrouted, half, nets:, conn: modes; fails on score < 90, kept < 99.9, drcNew > 0
cmmgui run TopoTest.cmm                kernel tests of Topo (triangulation, gates, taut traces)
```

Bench options: `--mode all|unrouted|half|nets:A,B|conn:NET#k|info|measure:FILE`, `--baseline FILE`, `--ses FILE`, `--out FILE`, `--classic`,
`--portfolio N`, `--astar`. Results go to `results/<stamp>/` (one log per run, `results.jsonl`) and `results/latest.jsonl`.

Memory: hackrf-one peaks at several GB with `--portfolio`; run `-j 2` there on small machines.
