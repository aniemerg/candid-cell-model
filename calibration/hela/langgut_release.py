"""Compare both HeLa S3 analytes under specified extract conventions.

Use separate error scales for concentrations and fractions. Fig. 1's
shared origins specify the start and are not scored. Every scored time
happens to be present on the frozen grid.
"""

import json
from pathlib import Path
import sys
from statistics import mean

from .langgut import LOCK, PRIMARY
from .measures import OUT, DATA, digest, read, write, write_json, native

DEST = OUT / "langgut"
PATH = DATA / "langgut/fig1_digitized.csv"
KEYS = {"A": ("q_whole_nM", "q_cyt_nM"), "B": ("Q_fraction", "Q_equal")}


def observed():
    rows = []
    for r in read(PATH):
        if r["oxygen_pct"] == "shared":
            continue
        d = 100.0 if r["unit"] == "percent" else 1.0
        rows.append(
            dict(
                oxygen=int(r["oxygen_pct"]),
                arm=r["condition"],
                panel=r["panel"],
                time_h=float(r["hours_after_q"]),
                observed=float(r["estimate"]) / d,
                read=float(r["digitization_halfwidth"]) / d,
            )
        )
    return rows


def evaluate(rows, reference=False):
    by = {(r["scenario"], int(r["oxygen"]), r["arm"], float(r["time_h"])): r for r in rows}
    if len(by) != len(rows):
        raise ValueError("Duplicate simulation point")
    conditions = list(dict.fromkeys((r["scenario"], int(r["oxygen"])) for r in rows))
    points, stats = [], []
    for tag, o in conditions:
        for obs in observed():
            if obs["oxygen"] != o:
                continue
            r = by[tag, o, obs["arm"], obs["time_h"]]
            for key in KEYS[obs["panel"]]:
                v = float(r[key])
                points.append(
                    dict(scenario=tag, endpoint=key, **obs, predicted=v, error=v - obs["observed"])
                )
                if reference and tag == PRIMARY:
                    p = 300.0 if obs["panel"] == "A" else 1.0
                    points.append(
                        dict(
                            scenario="instant",
                            endpoint=key,
                            **obs,
                            predicted=p,
                            error=p - obs["observed"],
                        )
                    )
    for tag, o in dict.fromkeys((r["scenario"], r["oxygen"]) for r in points):
        for arm in ("all", "a", "b"):
            for key in (*KEYS["A"], *KEYS["B"]):
                z = [
                    r
                    for r in points
                    if r["scenario"] == tag
                    and r["oxygen"] == o
                    and r["endpoint"] == key
                    and (arm == "all" or r["arm"] == arm)
                ]
                if not z:
                    continue
                result = native([r["predicted"] for r in z], [r["observed"] for r in z])
                stats.append(
                    dict(
                        scenario=tag,
                        oxygen=o,
                        arm=arm,
                        endpoint=key,
                        **result,
                        mae_low=mean(max(0.0, abs(r["error"]) - r["read"]) for r in z),
                        mae_high=mean(abs(r["error"]) + r["read"] for r in z),
                    )
                )
    return points, stats


def release(dest=DEST):
    m = json.loads((LOCK / "settings.json").read_text())
    f = LOCK / "forecast.csv.gz"
    if digest(f) != m["sha256"]:
        raise ValueError("Modified forecast")
    for key, rows in (("first", read(f)), ("clock", read(dest / "reconstructed.csv"))):
        p, s = evaluate(rows, reference=key == "first")
        write(dest / (key + "_points.csv"), p)
        write(dest / (key + "_metrics.csv"), s)
        for r in s:
            if (
                r["arm"] == "all"
                and r["scenario"] in ("late", "reference", "instant", "pulse")
                and r["endpoint"] in ("q_whole_nM", "Q_fraction")
            ):
                print(key, r["oxygen"], r["scenario"], r["endpoint"], r["n"], round(r["mae"], 4))
    write_json(
        dest / "observations.json",
        dict(
            source=m["study"],
            measurement_sha256=digest(PATH),
            question="Can the same transport and incorporation law account for both tRNA and free q?",
            role="Use first_metrics for the original forecast. The quantitative Fig. 1 outcomes were released after 523f80534. "
            "Condition a was correctly timed to the caption. Condition b should have two additional days of q-free culture. "
            "For clock_metrics, feed both on day 2 and delay adding q to b until day 4 as described in the caption. "
            "This is a protocol correction after learning the experimental outcome. Keep it separate.",
            scope="Each arm combines distinct dishes at successive times. "
            "MAE bounds move every point to the closest or farthest end of its reading range. No biological error bars. "
            "No volume calibration lets the whole-cell or cytosolic model identify extraction efficiency. "
            "Treat all doses and times here as development if used subsequently.",
        ),
    )


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
