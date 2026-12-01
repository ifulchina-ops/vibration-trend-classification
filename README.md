# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ifulchina-ops/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ifulchina-ops/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![License: 0BSD](https://img.shields.io/badge/License-0BSD-green.svg)](LICENSE)

Entry for the make.fun competition above. `main.py` (Python 3.13, standard
library only) reads each JSON case from the input directory and writes the
matching classification to the output directory.

## Approach

The classifier works in log-amplitude space with robust statistics
throughout, so heavy-tailed noise, isolated glitches, inactive floor
readings and restart transients do not move the result:

- **Inactive split** — floor readings are separated from active ones by the
  widest valid log-gap (with a level-based fallback and a contiguity guard
  so a low pre-step baseline is never mistaken for floor).
- **Sufficiency rules** — fewer than 15 active readings, an active span
  under 14 days, or a clear upward departure confined to the last 2–5
  readings all yield `insufficient_data`.
- **Model comparison** — O(n) prefix-sum scans seed a two-constant step
  model and four continuous rise shapes (linear, quadratic, square-root,
  two-slope); candidates are ranked by Huber robust cost, with a
  curvature check and a mid-post-level test separating genuine rises
  from steps.
- **Spike detection** — window-median peak delineation with elevation,
  duration and recovery gates, plus an operating-level veto so recurring
  machine levels are not read as changes.
- **Onset estimation** — local two-constant refits and fixed-baseline
  rescans place the onset inside the adjacent-reading bracket.

Large cases (up to 30,000 readings) stay within the per-case time cap via
thinned candidate search and prefix-median caching, and output is
byte-identical across runs.

## Results

- Public dev cases: 8/8 (label exact, onset inside the scored window).
- Synthetic suite (140 generated cases across all five labels, with
  irregular sampling, gaps, cycles, glitches and inactive blocks):
  labels 138/140; onset within tolerance on the clear majority of
  change cases.

## Run

```
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```
