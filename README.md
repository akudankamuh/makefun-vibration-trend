[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/akudankamuh/makefun-vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/akudankamuh/makefun-vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

A deterministic, standard-library-only Python entry for the make.fun
"Vibration Trend Classification and Onset Estimation" bounty.

## Interface

The program reads every `*.in` file in `MAKEFUN_INPUT_DIR` (default
`/input`). Each file is one JSON object with `timestamps` (elapsed days,
irregularly sampled) and `values` (vibration amplitudes). For each input
it writes a matching `*.out` file in `MAKEFUN_OUTPUT_DIR` (default
`/output`) containing one JSON line:

```json
{"label": "step_stable", "onset_time": 60.25}
```

Labels: `no_change`, `step_stable`, `sustained_rise`, `spike_recovery`,
`insufficient_data`. `onset_time` is the estimated start day of the
change, or `null` for `no_change` / `insufficient_data`. If the input
directory does not exist, JSON lines are read from stdin instead and
answers are written to stdout.

Run it with: `python3 main.py`

## How it works

- Analysis is in log space, since vibration changes are multiplicative.
- Off-period "floor" readings (a level far below the active level) are
  removed run by run — isolated singles and short runs only; a long low
  stretch is treated as a genuine level and kept.
- Insufficient-data rules come first: fewer than 15 active readings, an
  active span under 14 days, a departure with fewer than 7 readings /
  14 days after it to confirm it, or an elevated tail of 2–5 readings
  too close to the end.
- A two-pass scan (rough baseline, then a clean pre-departure baseline)
  finds the first sustained upward departure, gated by a 10-day
  forward majority or by a fresh multi-reading elevated run (for
  spikes).
- Shape split: a high hump whose tail returns near baseline is
  `spike_recovery`; otherwise the binned post-onset log slope separates
  a `sustained_rise` (total climb ≥ ~22%) from a `step_stable`.
- Onsets are walked back to the last baseline-level reading; for a
  rise, a flat-then-rising fit on binned medians — or a back-extrapolation
  when the whole post stretch rises on one straight line — locates the
  breakpoint first.
- No randomness, no wall clock, no network: two runs produce
  byte-identical output, and the scan is linear-time after sorting.

## License

MIT — see `LICENSE`.
