# Vibration Trend Classifier

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ghdhdhhake/vibration-classifier/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ghdhdhhake/vibration-classifier/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

A vibration trend classifier for the [make.fun bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08): it labels a sparse, irregular vibration series as `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, or `insufficient_data`, and estimates the onset time of the change. It separates the low floor readings of inactive periods from active readings, ignores isolated glitches and restart transients, and only claims a change when it is confirmed by enough readings on both sides.

## How to run

```sh
python3 main.py
```

Reads one JSON line per case from `MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line `{"label": ..., "onset_time": ...}` per case to `MAKEFUN_OUTPUT_DIR` (default `/output`). Python 3.13 standard library only, no network, no dependencies. Handles 4 to 30,000 readings per case in well under the 1.2 s limit.

---

<sub>Entered on [make.fun](https://make.fun/?ref=xyy46f9d&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>
