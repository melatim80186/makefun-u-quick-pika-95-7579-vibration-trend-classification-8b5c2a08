# Vibration Trend Classification and Onset Estimation

[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/melatim80186/makefun-u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/melatim80186/makefun-u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the [make.fun bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) — read an irregularly sampled vibration series, identify its underlying trend, and estimate the start of any lasting or temporary change.

## How it works

`main.py` (Python 3 stdlib only) classifies each series into one of five labels and, for a change, estimates its onset time:

- **Floor / active split** — inactive periods log low floor readings; the split is the largest log-gap near the bulk, so a large step is never mistaken for floor.
- **Rules A / B / C** — fewer than 15 active readings, or an active span under 14 days, is `insufficient_data`; a short elevated tail at the very end whose midpoint is under 7 days from the last reading is also `insufficient_data` (rule C).
- **Glitch removal** — isolated readings far from their neighbours (with agreeing neighbours) are dropped before analysis; glitch timestamps still count for rules A / B.
- **Change detection** — the best single L2 split on log-values, a mix-shift guard (a change in the mix of recurring operating levels is not a level change), and noise-adaptive elevated runs of a centred-median-smoothed series.
- **Spike vs step vs rise** — a run that ends early and recovers toward the baseline is a `spike_recovery`; a run reaching the end is a `step_stable` when the level stops climbing (flat late-vs-middle level and fast half-elevation), otherwise a `sustained_rise`.
- **Onset refinement** — for a rise, a quadratic fit to the raw values over the early run is extrapolated back to the baseline value, correcting the late detection of slow / accelerating rises.

## Validation

- Kit dev examples: **8/8 pass** (house checker).
- Synthetic stress test (100 cases, 20 per label, irregular sampling, floor readings, gaps, glitches, restart transients, two operating levels, weekly cycles, heavy-tail noise): **63/100**; per-label: step 15/20, spike 12/20, no-change 15/20, insufficient-data 17/20, sustained-rise 4/20 (slow rises masked by noise are the known weak spot — the dev rise, a 10x climb, is classified with onset within 4 days).

Runs in ~40–60 ms per case (cap 1.2 s).

## Usage

The harness runs `python3 -P -s main.py` once per case with `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` set; `main.py` reads the case's `<id>.in` (one JSON line with `timestamps` and `values`) and writes `<id>.out` (one JSON line with exactly `label` and `onset_time`).
