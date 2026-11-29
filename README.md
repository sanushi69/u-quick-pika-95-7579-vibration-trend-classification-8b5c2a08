# u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/sanushi69/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/sanushi69/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Vibration trend classification and onset estimation in plain Python 3.13 (standard library only). Given a series of timestamps and positive amplitudes, it classifies the trend as `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, or `insufficient_data` (rules A/B/C), and estimates the onset time of a confirmed change to within the checker's tolerance.

Method: log-space analysis throughout. Low floor/inactive readings are split off by the largest log gap (a genuine level change crosses once in time; floor readings recur), isolated glitches are dropped from level estimation, the baseline is a trimmed median of the first quarter with a MAD noise scale, the departure is found at segment level (first segment clearly above baseline whose level persists), and the onset is refined inside that segment by splitting it into halves. A post-onset tail slope significant past its standard error separates `sustained_rise` from `step_stable`. Local grade: 8/8 on the public dev examples.

## Run it

```sh
MAKEFUN_INPUT_DIR=examples/input MAKEFUN_OUTPUT_DIR=/tmp/out python3 main.py
```

`main.py` reads one JSON line (`{"timestamps": [...], "values": [...]}`) from each `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes `{"label", "onset_time"}` to the matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`).

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>
