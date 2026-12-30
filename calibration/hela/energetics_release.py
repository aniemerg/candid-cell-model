"""Score the committed forecasts against approximate Depaoli Fig. 2 digitization.

The source is one representative pair of traces. Time samples are correlated.
No frozen forecast is modified. No model parameters are fitted in this script.
"""
import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data/adenylates"
FROZEN = ROOT / "frozen/energetics"
OUT = ROOT / "outputs/energetics"


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def first_decline(time, value, drop=.01):
    """First sample after the maximum at least drop below it for 3 samples."""
    peak = int(np.argmax(value))
    for i in range(peak + 1, len(value) - 2):
        if np.all(value[i:i+3] <= value[peak] - drop):
            return float(time[i])
    return None


def main():
    obs = read(DATA / "depaoli_fig2e.csv")
    t = np.array([float(r["time_after_switch_s"]) for r in obs])
    y = np.array([float(r["mito_atp_ratio"]) for r in obs])
    g = np.array([float(r["cyt_glucose_ratio"]) if r["cyt_glucose_ratio"] else np.nan
                  for r in obs])
    onset = np.array([float(r["onset_s"]) for r in read(DATA / "depaoli_fig2b_candidates.csv")])
    observed = dict(peak_ratio=float(y.max()), peak_sample_s=float(t[y.argmax()]),
                    peak_within_005_start_s=float(t[y >= y.max() - .005][0]),
                    peak_within_005_end_s=float(t[y >= y.max() - .005][-1]),
                    first_decline_01_s=first_decline(t, y), late_530_ratio=float(y[-1]),
                    b_candidate_median_s=float(np.median(onset)))
    scores = []
    for file in ("predictions.csv", "sensitivity_predictions.csv"):
        pred = read(FROZEN / file)
        for name in dict.fromkeys(r["scenario"] for r in pred):
            rows = [r for r in pred if r["scenario"] == name]
            x = np.array([float(r["time_s"]) for r in rows])
            a = np.interp(t, x, [float(r["matrix_atp_ratio"]) for r in rows])
            b = np.interp(t, x, [float(r["cyt_glucose_ratio"]) for r in rows])
            row = dict(scenario=name, origin="plotted_switch", n_time_samples=len(t),
                       observed_peak=observed["peak_ratio"],
                       observed_peak_sample_s=observed["peak_sample_s"],
                       interpolated_peak=float(a.max()), interpolated_peak_s=float(t[a.argmax()]),
                       interpolated_decline_01_s=first_decline(t, a),
                       observed_decline_01_s=observed["first_decline_01_s"],
                       observed_late_530=observed["late_530_ratio"],
                       predicted_late_530=float(a[-1]))
            for label, mask in [("all", t >= 0), ("early", t <= 60),
                                ("rise", (t >= 60) & (t <= 300)),
                                ("late", t >= 360)]:
                err = a[mask] - y[mask]
                row[label + "_atp_mae"] = float(np.mean(np.abs(err)))
                row[label + "_atp_bias"] = float(np.mean(err))
            valid = np.isfinite(g)
            row["glucose_mae_when_trace_separable"] = float(np.mean(np.abs(b[valid] - g[valid])))
            scores.append(row)
    OUT.mkdir(parents=True, exist_ok=True)
    write(OUT / "depaoli_scores.csv", scores)
    print("Representative E:", observed)
    for r in sorted(scores, key=lambda r: r["all_atp_mae"]):
        print(r["scenario"], "ATP MAE", round(r["all_atp_mae"], 4),
              "peak", round(r["interpolated_peak"], 4),
              "at", r["interpolated_peak_s"], "s")


if __name__ == "__main__":
    main()
