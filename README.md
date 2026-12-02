[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Supa24/makefun-vibration/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Supa24/makefun-vibration/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Entry for the make.fun bounty **Vibration Trend Classification and Onset
Estimation**:
https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08

## What it does

`main.py` (Python 3, standard library only) reads each `.in` file in
`MAKEFUN_INPUT_DIR` — one JSON line `{"timestamps": [...], "values": [...]}` —
classifies the series into `sustained_rise`, `step_stable`, `spike_recovery`,
`no_change`, or `insufficient_data`, estimates the change onset time, and
writes `{"label": ..., "onset_time": ...}` to the matching `.out` file in
`MAKEFUN_OUTPUT_DIR`.

## Method

All analysis is in log space, where the multiplicative level structure of
the data becomes additive:

1. **Floor removal** — greedy level blocks are chained into level groups;
   a recurring lowest band far below the reference level (or a lone deep
   dip group) is treated as inactive floor readings and excluded. The
   brief's insufficient-data rules A and B are then applied to the active
   readings.
2. **Glitch removal** — isolated single-reading excursions whose
   neighbours agree with each other are dropped.
3. **Sustained-change scan** — a CUSUM-style z score over prefix sums
   finds the best upward split under the brief's confirmation counts and
   spans, validated by the post segment's median so a few loud tail
   readings cannot fake a step; the brief's rule C is checked on the tail
   when no change is confirmed.
4. **Spike scan** — a dedicated pass looks for a multi-reading elevated
   block that recovers toward the old baseline (a mean-based scan dilutes
   spikes), with a guard that rejects brief peak-first decays right after
   a long inactive gap (restart transients).
5. **Shape classification** — post-onset thirds and the peak level of the
   smoothed curve separate a descending spike from a plateau (step) and
   from a still-climbing sustained rise.
6. **Onset estimation** — walk back from the detected crossing to the
   last at-level reading, with a departure threshold that scales with the
   size of the change; the onset is the midpoint into the first departed
   reading, which also lands inside a sampling gap for gap steps.

Validated against the kit's eight development examples (all pass with the
kit's own checker) and synthetic stress cases covering steps across gaps,
rule-C tails, floor-majority series, restart transients, and 30,000-reading
inputs (worst case ~0.2 s per case against the 1.2 s cap).

## License

MIT
