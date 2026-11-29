# Vibration Trend Classification and Onset Estimation

[![Bounty](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/brendley224der/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/brendley224der/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

A pure-stdlib Python entry for the [make.fun bounty "Vibration Trend Classification and Onset Estimation"](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) ($20 USDC). It reads an irregularly sampled vibration series, classifies its underlying trend (`sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data`) and estimates the onset of any lasting or temporary change.

## How it works

All analysis runs in log10 amplitude space, where multiplicative cycles and noise become additive:

- **Floor readings** from inactive periods are split off at the largest gap in the sorted log-values, guarded so a genuinely low pre-change baseline is never mistaken for floor.
- **Insufficient data** follows the brief's rules A/B on active readings (fewer than 15, or an active span under 14 days).
- **Glitches** (isolated readings far above both neighbours) are dropped; centred rolling medians suppress cycles, noise and restart transients.
- **Onset** is the first sustained crossing of an adaptive departure threshold, with the brief's confirmation requirements (at least 6 readings before onset spanning 10 days, at least 7 at/after onset spanning 14 days).
- **Shape** comes from the post-onset thirds: a late level back near baseline with a high peak is a spike; a late level still rising is a sustained rise; otherwise the level plateaus and it is a step. A clear upward departure only at the very end with 2-5 elevated readings inside 7 days is insufficient data (rule C).
- For a sustained rise, a parabola fitted to the post-onset log-levels is extrapolated back to the baseline to refine the onset, which matters most for slow or accelerating rises.

## Run

```sh
python3 main.py
```

`main.py` reads one JSON line per `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes the matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`), using the same stem. Local test:

```sh
MAKEFUN_INPUT_DIR=examples/input MAKEFUN_OUTPUT_DIR=/tmp/vib-out python3 main.py
```

## License

MIT — see [LICENSE](LICENSE).

---

Optional: earn referral rewards, a second way to make money — join make.fun with my referral link: https://make.fun/r/9gnm68br
