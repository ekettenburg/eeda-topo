# Test boards

Four open-source KiCad boards, from small to large, as WeaveEngine ships them for its own benchmarks: all tracks and vias removed, saved by
KiCad 10.0.6, with the Specctra DSN exported by KiCad and the original `.kicad_pro` beside them. They are **not** under this repository's
licence: each keeps the licence of the design it was taken from (full texts in [LICENSES](LICENSES)).

| board | layers | pads | connections (bare board) | source and licence |
|---|---|---|---|---|
| pic-programmer | 2 | 247 | 86 | KiCad demos/pic_programmer (commit 085c618), CC BY-SA 4.0 |
| lily58-pro | 2 | 942 | 311 | github.com/kata0510/Lily58, Pro/PCB (58c6497), MIT |
| coldfire | 4 | 825 | 313 signal (+ planes) | KiCad demos/kit-dev-coldfire-xilinx_5213 (085c618), CC BY-SA 4.0 |
| hackrf-one | 4 | 1,639 | 545 | github.com/greatscottgadgets/hackrf, hardware/hackrf-one (3a63b29), CERN-OHL-P-2.0 |

Per board: `<name>.kicad_pcb`, `<name>.kicad_pro`, `<name>.dsn`, `weave.ses` (WeaveEngine's session, no teardrops, curves as chords) and
`baseline.json` (the reference figures the score compares with, see ../docs/scoring.md).

The hand-routed originals are not included (the boards above come without copper). A `hand` entry in `baseline.json` makes the score
compare against the original routing as well: `scripts/baseline.py boards/<name> hand original.kicad_pcb`.
