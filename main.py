"""Vibration trend classification and onset estimation.

Reads each .in file in MAKEFUN_INPUT_DIR (default /input): a JSON object
{"timestamps": [...], "values": [...]} holding an irregularly sampled
vibration series. Writes the matching .out file in MAKEFUN_OUTPUT_DIR
(default /output): {"label": <label>, "onset_time": <number or null>}.

Method (all in log10 amplitude space, standard library only):
  1. Split off low inactive ("floor") readings: the largest gap in the
     sorted log-values, when it is wide, separates the floor cluster.
  2. insufficient_data rules A (fewer than 15 active readings) and B
     (active span under 14 days) take precedence over shape.
  3. Find the first sustained upward departure from the running pre
     median (rolling-median smoothed, glitch resistant). The onset is
     the midpoint between the last pre-departure and first departed
     active readings, so it can fall inside a sampling gap.
  4. Classify the post-onset shape: still rising at the end ->
     sustained_rise; elevated then recovered toward baseline ->
     spike_recovery; elevated and flat -> step_stable. A clear upward
     departure confined to the very end (rule C) -> insufficient_data.
"""

import json
import math
import os
from bisect import insort

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")


def median(xs):
    s = sorted(xs)
    n = len(s)
    m = n // 2
    return s[m] if n % 2 else 0.5 * (s[m - 1] + s[m])


def median_sorted(s):
    n = len(s)
    m = n // 2
    return s[m] if n % 2 else 0.5 * (s[m - 1] + s[m])


def rolling_median(xs, w=5):
    n = len(xs)
    h = w // 2
    return [median(xs[max(0, i - h):i + h + 1]) for i in range(n)]


def classify(t, v):
    n = len(v)
    if n == 0:
        return "insufficient_data", None
    y = [math.log10(x) for x in v]

    # --- 1. floor / inactive readings: largest gap in sorted log values
    order = sorted(range(n), key=lambda i: y[i])
    sy = [y[i] for i in order]
    gap, gj = 0.0, -1
    for j in range(n - 1):
        if sy[j + 1] - sy[j] > gap:
            gap, gj = sy[j + 1] - sy[j], j
    active = [True] * n
    if gap >= 0.18 and 0 < gj + 1 <= 0.65 * n:
        thr = 0.5 * (sy[gj] + sy[gj + 1])
        active = [y[i] > thr for i in range(n)]
    idx = [i for i in range(n) if active[i]]
    at = [t[i] for i in idx]
    ay = [y[i] for i in idx]
    m = len(idx)

    # --- 2. insufficient_data rules A and B (precedence over shape)
    if m < 15 or at[-1] - at[0] < 14.0:
        return "insufficient_data", None

    s = rolling_median(ay, 5)

    # --- 3. first sustained upward departure
    # The pre median is maintained in an insertion-sorted list and the
    # noise estimate refreshed only every 16 candidates, so the scan
    # stays fast even for the largest inputs (30000 readings).
    onset_k = None
    pre_sorted = sorted(ay[:6])
    noise = None
    for k in range(6, m - 1):
        if k > 6:
            insort(pre_sorted, ay[k - 1])
        if at[k - 1] - at[0] < 10.0:
            continue  # a confirmed change needs 6 pre readings over 10+ days
        pre = median_sorted(pre_sorted)
        if noise is None or k % 16 == 0:
            noise = median([abs(x - pre)
                            for x in ay[max(0, k - 200):k]]) * 1.4826
        delta = max(0.05, 2.2 * noise)
        nxt = s[k:k + 8]
        need = min(6, len(nxt))
        if sum(1 for x in nxt if x > pre + delta) >= need and len(nxt) >= 2:
            onset_k = k
            # walk back to the first smoothed reading past the threshold:
            # confirmation above lags the true departure by a few readings
            while onset_k > 6 and s[onset_k - 1] > pre + delta:
                onset_k -= 1
            break
    if onset_k is None:
        return "no_change", None

    k = onset_k
    pre_level = median(ay[:k])
    onset_time = 0.5 * (at[k - 1] + at[k])
    post = ay[k:]
    post_t = at[k:]
    pc = len(post)

    # --- rule C: clear upward departure only at the very end
    if pc <= 5 and (at[-1] - onset_time) < 7.0:
        return "insufficient_data", None
    # confirmed changes need 7+ post readings spanning 14+ days;
    # anything short of that with a short tail is treated as rule C
    if pc < 7 and (at[-1] - onset_time) < 7.0:
        return "insufficient_data", None

    # --- 4. post-onset shape
    third = max(2, pc // 3)
    first_lvl = median(post[:third])
    mid_lvl = median(post[third:2 * third]) if pc >= 6 else first_lvl
    last_lvl = median(post[-third:])
    elev = max(first_lvl, mid_lvl)

    if (last_lvl - first_lvl > 0.10 and last_lvl >= mid_lvl - 0.03
            and last_lvl - pre_level > 0.05):
        return "sustained_rise", onset_time
    if (elev - pre_level > 0.05 and elev - last_lvl > 0.07
            and last_lvl - pre_level < 0.6 * (elev - pre_level)):
        return "spike_recovery", onset_time
    if last_lvl - pre_level > 0.04:
        return "step_stable", onset_time
    if elev - pre_level > 0.05 and last_lvl - pre_level < 0.10:
        return "spike_recovery", onset_time
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), encoding="utf-8") as f:
            data = json.loads(f.readline())
        label, onset = classify(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
