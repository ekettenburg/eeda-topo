# Results

2026-12-05 (evening), `scripts/run-parallel.sh -j 2`, mode all: traces drawn from an exact funnel through the gate windows (WeaveEngine 13.1), corners as arcs on tangents, no relaxation

```
board             mode            score   routed   total   open   vias   length    drc    kept   secs   
coldfire          all             95      478      478     0      384    7643.1    0      100    1234.4 
hackrf-one        all             89.8    951      953     2      585    7132.5    0      100    1478.2 
lily58-pro        all             100     311      311     0      72     3808.2    0      100    533.3  
pic-programmer    all             100     86       86      0      0      1394.3    0      100    11.2   
mean score 96.2 over 4 run(s)
```

Second run, same build (default, no settings): coldfire 89.8 (1 open, 373 vias, 1161 s), hackrf-one 89.9 (1 open, 606 vias, 1295 s), lily58-pro and pic as above: mean 94.9.
The last one or two connections vary from run to run (the portfolio and rip-up stop on time limits), so coldfire is complete in some runs, not all.

coldfire is complete for the first time (all 478 connections, plane pads included; DRC 0). Before, the relaxation started at the gate midpoints and
settled in zigzags that crossed their neighbours even where the gate order was consistent: of 411 planned pieces, 156 met another and 128 had over 100 points;
drawn from the funnel, 83 meet another (mostly a few hundredths of a millimetre short of what they owe) and 11 have over 100 points. One variant on coldfire:
3 open, 700 s before; 1 open, 570 s after. The layer pull (option `layerPull`: discs at each other's nearest point, up to 4 rounds) did not reduce the conflicts and
stays off.

2026-12-05 (latest), `scripts/run-parallel.sh -j 2`, mode all: rip-up and reroute (the ripped copper is routed again before the rip is judged), disc repair of taut traces, pour zones restored between portfolio variants

```
board             mode            score   routed   total   open   vias   length    drc    kept   secs   
coldfire          all             89.6    476      478     2      352    7601.5    0      100    1533.4 
hackrf-one        all             89.8    951      953     2      636    7097.9    0      100    871.6  
lily58-pro        all             100     311      311     0      52     3843      0      100    475.3  
pic-programmer    all             100     86       86      0      0      1403      0      100    10.5   
mean score 94.8 over 4 run(s)
```

Option `nudgeParts` (off: not part of the baseline, which keeps placement) on coldfire, one variant: 24 positions tried, no part moved, 654 s.

2026-12-05 (later), `scripts/run-parallel.sh -j 2`, mode all: plane fan-out with a dog-leg escape, open portfolio via cost 12 first

```
board             mode            score   routed   total   open   vias   length    drc    kept   secs   
coldfire          all             88.9    472      478     6      333    7273.3    0      100    1010.8 
hackrf-one        all             89.5    948      953     5      611    6934.7    0      100    1267   
lily58-pro        all             100     311      311     0      52     3844.6    0      100    568.4  
pic-programmer    all             100     86       86      0      0      1403      0      100    7.8    
mean score 94.6 over 4 run(s)
```

coldfire: 4 signal opens (DSI, PWM1, CANRX, CLKOUT, all at the MCU) and 2 plane pads. hackrf-one varies between 3 and 6 open from run to run
(time limits inside the phases; the other board on the machine changes the timing).

2026-12-05, `scripts/run-parallel.sh -j 2`, mode all, eeda-topo (default preset: plane fan-out/join, open portfolio within 1300 s, quality portfolio 600 s)

```
board             mode            score   routed   total   open   vias   length    drc    kept   secs   
coldfire          all             88.5    470      478     8      317    7273.4    0      100    976.9  
hackrf-one        all             89.7    950      953     3      600    6919.6    0      100    1172   
lily58-pro        all             100     311      311     0      52     3844.6    0      100    545.8  
pic-programmer    all             100     86       86      0      0      1403      0      100    7.5    
mean score 94.5 over 4 run(s)
```

lily58-pro and pic-programmer are complete, so their time includes the quality portfolio (variants race for fewer vias / less length).

Previous:

2026-12-04, `scripts/run-parallel.sh`, mode all, eeda-topo (default preset, portfolio 2)

```
board             mode            score   routed   total   open   vias   length    drc    kept   secs   
coldfire          all             86.2    458      478     20     339    7239.3    0      100    513.7  
hackrf-one        all             89.4    947      953     6      738    6754.1    0      100    827.4  
lily58-pro        all             97      311      311     0      137    3624.5    0      100    28.1   
pic-programmer    all             95      86       86      0      5      1421.7    0      100    0.8    
mean score 91.9 over 4 run(s)
```

Same boards with the A* router alone: see eeda-router/docs/results.md (mean 91.8; coldfire 19 open / 355 vias, hackrf-one 14 open / 723 vias, 123 s / 116 s).

Notes
* `total` counts every connection the eeda ratsnest has on the bare board, plane (pour) pads included (coldfire 478, hackrf-one 953), while WeaveEngine's
  own report counts 313 / 545 signal connections and leaves 62 / 55 plane pads unjoined. A run with a few open connections is therefore not
  directly comparable to "313/313"; the open ones here are mostly plane joins. Signal-only opens are in each run's log.
* Baselines (WeaveEngine, no teardrops): pic-programmer 86 conn / 0 vias / 1440 mm; lily58-pro 311 / 95 / 4686 mm; coldfire 313 / 189 / 7932 mm (820 s);
  hackrf-one 545 / 380 / 7103 mm (1148 s). No hand-routed baselines yet. The bonus only applies when a board is fully routed (pic, lily).
* Machine: 4 cores, the runs above used `-j 4` (A*) and `-j 2` (topo). Times include the topo portfolio (2 extra variants while open).
