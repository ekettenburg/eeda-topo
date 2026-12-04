# Scoring

Identical to eeda-router: [router/docs/scoring.md](../router/docs/scoring.md). In short, `90 * routed/total`, plus up to 10 from length and
vias against the best complete reference (Weave's own output, or the hand routing when `baseline.json` has it) only when everything is routed.
For this router the interesting comparison is the one against **WeaveEngine's real output** in `boards/*/baseline.json`.
