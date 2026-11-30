# Vibration Trend Classification and Onset Estimation

An entry for make.fun's "Vibration Trend Classification and Onset
Estimation" bounty: read an irregularly sampled vibration series,
classify its underlying trend, and estimate the start of any lasting
or temporary baseline change.

## Run

The program follows the make.fun program/v1 contract: it reads each
`.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) — a JSON object
`{"timestamps": [...], "values": [...]}` — and writes the matching
`.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`):

```sh
python3 main.py
```

Output per case: `{"label": <label>, "onset_time": <number or null>}`
with label one of `sustained_rise`, `step_stable`, `spike_recovery`,
`no_change`, `insufficient_data`. Python 3.13, standard library only,
deterministic, no network.

## Method

All analysis is in log10 amplitude space:

1. Low inactive ("floor") readings are split off at the largest gap in
   the sorted log-values when that gap is wide.
2. The `insufficient_data` rules are applied first: fewer than 15
   active readings, or an active span under 14 days.
3. The onset is the first sustained upward departure from the running
   pre-change median (rolling-median smoothed, so isolated glitches
   and brief restart transients do not trigger it), reported as the
   midpoint between the last pre-departure and first departed active
   readings — so it can fall inside a sampling gap.
4. The post-onset shape decides the label: still rising at the end is
   `sustained_rise`; elevated then recovered toward the baseline is
   `spike_recovery`; elevated and flat is `step_stable`. A clear
   upward departure confined to the very end of the series is
   `insufficient_data` (rule C).

## License

MIT — see `LICENSE`.
