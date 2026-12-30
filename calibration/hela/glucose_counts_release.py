"""Six conditional cell-count forecasts and the difference in expansion."""

import json
from math import log2, log
from pathlib import Path
import sys

from .glucose_counts import CORRECTED, LOCK, FIRST, BAR, SOURCE, anchors
from .measures import OUT, digest, native, read, write, write_json

DEST = OUT / "glucose_counts"


def released():
    return {
        (r["medium"], int(r["time_h"])): (
            float(r["cell_concentration_cells_mL"]),
            float(r["digitization_uncertainty_cells_mL"]),
        )
        for r in read(SOURCE / "sci_2025_remaining.csv")
    }


def compare(rows, start, observations):
    points, ratios, metrics = [], [], []
    for tag in dict.fromkeys(r["scenario"] for r in rows):
        by_key = {(r["medium"], int(float(r["time_h"]))): r for r in rows if r["scenario"] == tag}
        pts, ctr = [], []
        for m, (n, w) in start.items():
            prev = n
            prev_pred = float(by_key[m, 24]["cells_per_mL"])
            for t in (48, 72, 96):
                y, err = observations[m, t]
                r = by_key[m, t]
                p = float(r["cells_per_mL"])
                ratio = float(r["relative"])
                low = (y - err) / (n + w)
                high = (y + err) / (n - w)
                pts.append(
                    dict(
                        scenario=tag,
                        medium=m,
                        time_h=t,
                        observed=y,
                        halfwidth=err,
                        predicted=p,
                        residual=p - y,
                        log2_residual=log2(p / y),
                        observed_ratio=y / n,
                        predicted_ratio=ratio,
                        ratio_low=low,
                        ratio_high=high,
                        net_rate_h=log(y / prev) / 24.0,
                        predicted_rate_h=log(p / prev_pred) / 24.0,
                        glucose_mM=r.get("glucose_mM"),
                        glutamine_mM=r.get("glutamine_mM"),
                        remaining_ATP_fmol=r.get("ATP_fmol"),
                    )
                )
                prev, prev_pred = y, p
        for t in (48, 72, 96):
            a, b = tuple(
                next(r for r in pts if r["time_h"] == t and r["medium"] == m) for m in ("MC", "M2")
            )
            y = log2(a["observed_ratio"] / b["observed_ratio"])
            p = log2(a["predicted_ratio"] / b["predicted_ratio"])
            ctr.append(
                dict(
                    scenario=tag,
                    time_h=t,
                    observed=y,
                    predicted=p,
                    residual=p - y,
                    low=log2(a["ratio_low"] / b["ratio_high"]),
                    high=log2(a["ratio_high"] / b["ratio_low"]),
                )
            )
        for key, values, func in (
            ("log2_concentration", pts, log2),
            ("cells_per_mL", pts, float),
            ("high_log2", pts[:3], log2),
            ("low_log2", pts[3:], log2),
            ("log2_expansion_contrast", ctr, float),
        ):
            metrics.append(
                dict(
                    scenario=tag,
                    group=key,
                    **native(
                        [func(r["predicted"]) for r in values],
                        [func(r["observed"]) for r in values],
                    ),
                )
            )
        ratios.extend(ctr)
        points.extend(pts)
    return points, ratios, metrics


def release(dest=DEST):
    for folder, source, prefix in ((CORRECTED, BAR, ""), (LOCK, FIRST, "superseded_")):
        h = json.loads((folder / "settings.json").read_text())
        path = folder / "predictions.csv"
        if digest(path) != h["prediction_sha256"] or digest(SOURCE / source) != h["anchor_sha256"]:
            raise ValueError("Results or starting counts changed")
        records = compare(read(path), anchors(source), released())
        for name, rows in zip(("points", "contrasts", "metrics"), records, strict=True):
            write(dest / (prefix + name + ".csv"), rows)
        if not prefix:
            for r in records[-1]:
                if r["group"] == "log2_concentration":
                    print(r["scenario"], round(r["mae"], 5))
    write_json(
        dest / "context.json",
        dict(
            source=h["source"],
            primary=h["primary"],
            baseline=h["baseline"],
            null=h["null"],
            role="CCL-2 external conditional comparison. Use MC bar TOP at 24 h, not center. "
            "Corrected before subsequent counts were supplied to the modeler. The "
            "extractor had seen preliminary pixel coordinates. Superseded files show "
            "the original input error, excluded from model selection and scoring.",
            interpretation="At 24 h counts differ across arms. Separate effects of initial "
            "density and media schedule are unresolved. A log ratio of two expansions "
            "conditions out an overall count scale. It does not isolate glucose causally. "
            "The changing count combines division, death, detachment and sampling. The "
            "initial population law has no clearance and therefore cannot predict a fall.",
            uncertainty="Reading allowance only. The count protocol and replicate-level scatter "
            "are not documented. Do not interpret the last low count as mechanistic "
            "proof of starvation death.",
        ),
    )


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
