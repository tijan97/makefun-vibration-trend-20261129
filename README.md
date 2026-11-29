# Vibration Trend Classification and Onset Estimation

Entry for the make.fun bounty
[u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
($20, winner takes all).

`main.py` (Python 3.13, standard library only) reads each `.in` file in
`MAKEFUN_INPUT_DIR` (default `/input`) — one UTF-8 JSON line with
`timestamps` (strictly increasing elapsed days) and `values` (positive
amplitudes) — and writes one UTF-8 JSON line
`{"label": ..., "onset_time": ...}` to the matching `.out` file in
`MAKEFUN_OUTPUT_DIR` (default `/output`).

## Method

All analysis is in log-amplitude space, which makes the multiplicative
baseline changes additive.

1. **Inactive floor removal.** Inactive periods log low floor readings
   interleaved with (or blocking) the active level. The largest gap in the
   sorted log-values splits off the low cluster, but only when the two
   clusters overlap in time (a genuine step is time-separated) and the level
   ratio is large — so a real step is never mistaken for a floor.
2. **Glitch removal.** A reading that deviates strongly from both its
   neighbours while the neighbours agree is an isolated sensor glitch.
   Glitches still count for the insufficient-data rules, which use the
   active (floor-excluded) series.
3. **Rules A / B.** Fewer than 15 active readings, or an active span under
   14 days, is `insufficient_data` regardless of shape.
4. **Change search on binned medians.** Equal-count time bins (robust to
   uneven sampling, gaps and cycles) are scored with changepoint models:
   a peak-plus-recovery model for `spike_recovery`, a two-line (bilinear)
   model for `sustained_rise`, and a two-constant model for `step_stable`.
   Effect sizes must clear noise-adaptive thresholds, a step must be a new
   level (not a return to the early level), a step whose pre- or
   post-segment keeps rising is a rise, and a departure confined to the
   last few readings is unconfirmed.
5. **Onsets.** Step/spike onsets use the half-height crossing of the level
   change; rise onsets use the first sustained local-slope jump in raw
   amplitude (the early rise is too weak for a changepoint fit to locate).
   Onsets are midpoints of the bracketing active readings, so they sit
   inside the checker's ±4-day bracket tolerance.
6. **Rule C.** A clear upward departure only at the very end with 2–5
   elevated readings inside 7 days is `insufficient_data`; restart
   transients, returns to an earlier high regime, and lone glitches do
   not trigger it. Anything else judgeable is `no_change`.

## Verification

- Dev examples: 8/8 pass with the kit's checker
  (`examples/reference/checker/main.ts`).
- A 30-case synthetic suite built to mimic the brief (all five labels,
  rules A/B/C, floor blocks, gaps, restart transients, weekly cycles,
  glitches, ramp/overshoot steps, two-stage and decelerating rises,
  spikes with gaps and partial recovery): 29/30 pass; the one miss is
  the onset of an extremely slow rise (×1.6 over 70 days, label correct).
- Deterministic across runs (byte-identical outputs); a 30,000-reading
  case runs in ~0.2 s, well under the 1.2 s cap.

## Layout

- `main.py` — the whole entry (single file, no dependencies).
- `LICENSE` — MIT.
- `.makefun/owner.json` — payout-wallet claim file.
