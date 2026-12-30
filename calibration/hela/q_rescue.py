"""Freeze an activity-restoration prediction for Langgut and Reisser Fig. 2.

The qualitative response to TPA is already described in the abstract.
Only the quantitative extent is reserved. Use 150 nM, 8 h as captioned,
with the conflicting 300 nM and 24 h Methods description as sensitivity.
"""

from pathlib import Path
import sys

from .langgut_conditions import prepare, dose
from .q_activity import DEST
from .measures import read, FROZEN, digest, write, write_json

LOCK = FROZEN / "q_rescue"
CONDITIONS = ("q", "PDGF", "EGF", "both", "TPA")
PROTOCOLS = {"caption": (150.0, 8.0), "methods": (300.0, 24.0)}


def panel():
    return {
        (int(r["oxygen"]), r["arm"]): float(r["active_fraction"])
        for r in read(DEST / "parameters.csv")
    }


def hypothesis():
    m = panel()
    basal = m[7, "b"]
    rescues = dict(fresh=m[7, "a"], aged=m[21, "b"], complete=1.0, unchanged=basal)
    profiles = {
        name: {g: level if g != "q" else basal for g in CONDITIONS}
        for name, level in rescues.items()
    }
    profiles["tp_only"] = {g: m[7, "a"] if g == "TPA" else basal for g in CONDITIONS}
    profiles["joint"] = {g: m[7, "a"] if g in ("TPA", "both") else basal for g in CONDITIONS}
    profiles["ungated"] = {g: 1.0 for g in CONDITIONS}
    return profiles


def predict(folder=LOCK):
    profiles = hypothesis()
    pre = prepare("late", 7)["b"]
    rows = []
    traces = []
    for source, (q, t) in PROTOCOLS.items():
        cache = {}
        for name, profile in profiles.items():
            for condition, activity in profile.items():
                if activity not in cache:
                    z = dose(
                        pre,
                        "b",
                        name,
                        7,
                        tgt=activity,
                        q_nM=q,
                        samples=(0.0, 1.0, 2.0, 4.0, 8.0, 12.0, 16.0, 24.0),
                    )
                    traces.extend(dict(protocol=source, dose_nM=q, **r) for r in z)
                    cache[activity] = next(r for r in z if r["time_h"] == t)
                v = cache[activity]
                rows.append(
                    dict(
                        protocol=source,
                        dose_nM=q,
                        exposure_h=t,
                        model=name,
                        condition=condition,
                        activation=activity,
                        modified=v["Q_fraction"],
                        free_nM=v["q_whole_nM"],
                    )
                )
            print(
                source,
                name,
                round(rows[-5]["modified"], 4),
                round(rows[-1]["modified"], 4),
                flush=True,
            )
    write(folder / "traces.csv", traces)
    write(folder / "predictions.csv", rows)
    write_json(
        folder / "settings.json",
        dict(
            source="https://doi.org/10.1093/nar/23.13.2488",
            role="Same-study quantitative challenge. Qualitative loss and reactivation by TPA known. No Fig. 2 values or bar ordering by height used.",
            protocol="HeLa S3 at 7% oxygen, day-2 medium feed and day-4 q dose. No pretreatment arms. "
            "Use the Fig. 2 caption (150 nM at 8 h). Methods instead give 300 nM at 24 h. The latter overlaps the Fig. 1 calibration.",
            primary="fresh",
            reference="unchanged",
            hypothesis="All stimulation arms restore effective TGT activity to the 7% fresh-medium value inferred from Fig. 1 at 24 h. "
            "Only the pre-existing complex's catalytic activity is changed. No fitted response to individual agonists or causal PKC model. "
            "The unstimulated arm uses the 7% aged-medium estimate. Aged restores only to 21% aged. "
            "Complete restores the full original active pool. tp_only and joint restrict reactivation. Ungated ignores all regulation.",
            score="Primary absolute error in change of tRNA occupancy with TPA relative to q alone. "
            "Secondary mean absolute error in all five occupancies and in all four agonist-minus-q differences. "
            "Control and treated dishes are not paired biological replicates.",
            fitted_activity_sha256=digest(DEST / "parameters.csv"),
            sha256=digest(folder / "predictions.csv"),
        ),
    )


if __name__ == "__main__":
    predict(Path(sys.argv[1]) if len(sys.argv) > 1 else LOCK)
