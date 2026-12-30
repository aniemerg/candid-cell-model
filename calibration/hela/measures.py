"""Common scoring and output for the HeLa experiments. Fractions are 0 to 1."""
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = HERE / "data"
OUT = HERE / "outputs"
FROZEN = HERE / "frozen"


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def read(path):
    path = Path(path)
    reader = gzip.open if path.suffix == ".gz" else open
    with reader(path, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(path, records):
    """Ordered UTF-8, compact finite numbers and deterministic gzip."""
    path = Path(path)
    path.parent.mkdir(exist_ok=True, parents=True)
    records = iter(records)
    first = next(records)
    with path.open("wb") as raw:
        stream = (gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=6)
                  if path.suffix == ".gz" else raw)
        with io.TextIOWrapper(stream, encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(first), lineterminator="\n")
            writer.writeheader()

            def format_row(record):
                out = {}
                for key, v in record.items():
                    if isinstance(v, (float, np.floating)):
                        if not np.isfinite(v):
                            raise ValueError(f"Nonfinite {key} in {path}")
                        out[key] = format(v, ".10g")
                    else:
                        out[key] = v
                return out

            writer.writerow(format_row(first))
            writer.writerows(map(format_row, records))


def native(predicted, observed):
    """Original-unit residuals. Include signed zeros and non-detections only if measured."""
    p, y = np.asarray(predicted, dtype=float), np.asarray(observed, dtype=float)
    if y.shape != p.shape or not y.size or not (np.isfinite(p).all() and np.isfinite(y).all()):
        raise ValueError("Match finite predictions and measurements explicitly")
    r = p - y
    return dict(n=int(y.size), bias=float(r.mean()), mae=float(np.abs(r).mean()),
                rmse=float(np.sqrt(np.mean(r ** 2))), worst=float(np.max(np.abs(r))))


def fold(predicted, observed):
    """Across positive matched pairs. Centering is diagnostic for a study scale shift."""
    p, y = np.asarray(predicted, dtype=float), np.asarray(observed, dtype=float)
    if p.shape != y.shape or not y.size or not (np.isfinite(p).all() and np.isfinite(y).all()):
        raise ValueError("Align the comparison first")
    if (p <= 0).any() or (y <= 0).any():
        raise ValueError("Resolve signs, bounds and detected zeros before log scoring")
    r = np.log2(p / y)
    shift = float(np.median(r))
    ae = np.abs(r)
    centered = np.abs(r - shift)
    rho = None
    if y.size >= 3 and np.ptp(y) > 0 and np.ptp(p) > 0:
        rho = float(spearmanr(p, y).statistic)
    return dict(n=int(y.size), median_log2_bias=shift,
                median_abs_log2=float(np.median(ae)),
                median_fold=float(2**np.median(ae)),
                p90_abs_log2=float(np.quantile(ae, .90)),
                within_2x=float(np.mean(ae <= 1)),
                within_4x=float(np.mean(ae <= 2)),
                centered_median_abs_log2=float(np.median(centered)),
                centered_within_2x=float(np.mean(centered <= 1)), spearman=rho)


def first_cross(time_h, fraction, level=.5):
    """First upward crossing, linear interpolation within the sampling bracket."""
    t, y = np.asarray(time_h, dtype=float), np.asarray(fraction, dtype=float)
    if t.shape != y.shape or not y.size or np.any(np.diff(t) <= 0):
        raise ValueError("Times must increase within a curve")
    indices = np.flatnonzero(y >= level)
    if not indices.size:
        return dict(status="right_censored", lower_h=float(t[-1]), upper_h=None, crossing_h=None)
    i = int(indices[0])
    if i == 0:
        return dict(status="at_start", lower_h=None, upper_h=float(t[0]), crossing_h=None)
    h = t[i - 1] + (t[i] - t[i - 1]) * (level - y[i - 1]) / (y[i] - y[i - 1])
    return dict(status="bracketed", lower_h=float(t[i - 1]), upper_h=float(t[i]), crossing_h=float(h))


def trajectory(time_h, observed, predicted):
    """Starting fractions condition the calculation. Score later observations once."""
    t, y, p = map(np.asarray, (time_h, observed, predicted))
    if len(t) < 2 or t[0] != 0:
        raise ValueError("Include the measured start")
    score = native(p[1:], y[1:])
    obs, pred = first_cross(t, y), first_cross(t, p)
    paired = obs["status"] == pred["status"] == "bracketed"
    score.update(start_error=float(p[0] - y[0]),
                 observed_crossing=obs["status"], observed_low_h=obs["lower_h"],
                 observed_high_h=obs["upper_h"], observed_t50_h=obs["crossing_h"],
                 predicted_crossing=pred["status"], predicted_t50_h=pred["crossing_h"],
                 t50_error_h=pred["crossing_h"] - obs["crossing_h"] if paired else None,
                 within_bracket=(int(obs["lower_h"] <= pred["crossing_h"] <= obs["upper_h"])
                                 if paired else None))
    return score
