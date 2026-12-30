"""Jointly challenge the extract and occupancy in *fresh* HeLa S3 medium.

One effective late TGT fraction per law, using only the same 21% O2
24 h occupancy. The early timing and the approximate half activity
were motivated by the 21% curve. Use the same schedule without
re-estimation at 7%. Both sets of traces were already known.
"""

from dataclasses import asdict, replace
from pathlib import Path
from statistics import mean
import sys
from scipy.optimize import brentq

from runs.hela.q_transient import Response
from runs.hela.context import WHOLE_CELL_PL
from runs.hela.queuine import SPECIES
from .langgut_conditions import prepare, SAMPLES
from .langgut_release import observed
from .ledger import one
from .measures import OUT, write, write_json, native

DEST = OUT / "q_transient"
OUTCOMES = {"A": "q_whole_nM", "B": "Q_fraction"}
SCHEDULES = (
    "constant",
    "joint",
    "carrier",
    "exchange",
    "one_hour",
    "two_hours",
    "slow",
    "fast",
    "intact",
)


def law(tag, late):
    joint = Response(late)
    return {
        "constant": Response(late, tgt_h=0.0, carrier_h=0.0),
        "intact": Response(1.0, tgt_h=0.0, carrier_h=0.0),
        "carrier": replace(joint, tgt_h=0.0),
        "exchange": replace(joint, carrier_h=0.0),
        "joint": joint,
        "one_hour": replace(joint, carrier_h=1.0),
        "two_hours": replace(joint, tgt_h=2.0),
        "slow": replace(joint, early_tgt=0.40),
        "fast": replace(joint, early_tgt=0.60),
    }[tag]


def occupancy(cell, r):
    return sum(w * r["fraction_" + g] for g, w in zip(SPECIES, cell.pools, strict=True)) / sum(
        cell.pools
    )


def fit(pre, tag):
    if tag == "intact":
        return 1.0
    y = next(
        r["observed"]
        for r in observed()
        if r["oxygen"] == 21 and r["arm"] == "a" and r["panel"] == "B" and r["time_h"] == 24
    )
    # Avoid reintegrating the common first hour at every trial.
    c = pre.cell
    start = float(pre.times[-1])
    setup = law(tag, 0.0)
    before = pre
    if setup.tgt_h > 0:
        before = list(setup.expose(pre, [setup.tgt_h]))[-1]

    def difference(x):
        after = law(tag, x)
        if before is pre:
            last = list(after.expose(pre, [24.0]))[-1]
        else:
            last = before
            for left, right in zip(
                (setup.tgt_h, max(setup.tgt_h, setup.carrier_h)), (setup.carrier_h, 24.0)
            ):
                if right <= left:
                    continue
                u = after.interval(pre.inputs.condition, left)
                last = last.continue_with([start + right], u)
        return occupancy(c, last.rows()[-1]) - y

    return brentq(difference, 0.0, 1.0, xtol=1e-7, rtol=1e-6)


def parameters(tag):
    return law(tag, float(one(DEST / "parameters.csv", scenario=tag)["late_tgt"]))


def profile(pre, oxygen, tag, response, rtol=2e-7):
    c = pre.cell
    start = float(pre.times[-1])
    data = []
    for piece in response.expose(pre, SAMPLES, rtol=rtol):
        shifts = dict(piece.inputs.condition.activity)
        for r in piece.rows():
            q_amol = r["cytosol_q_pmol"] * 1.0e6 / r["cells"]
            data.append(
                dict(
                    scenario=tag,
                    oxygen=oxygen,
                    time_h=r["time_h"] - start,
                    q_whole_nM=1e3 * q_amol / WHOLE_CELL_PL,
                    q_cyt_nM=1.0e3 * r["q_uM"],
                    Q_fraction=occupancy(c, r),
                    Q_equal=mean(r["fraction_" + g] for g in SPECIES),
                    q_medium_nM=r["medium_q_pmol"] / c.well.medium_ml,
                    cells=r["cells"],
                    tgt_u=r["tgt_u"],
                    available_tgt_u=r["tgt_u"] * shifts["QTRT1"],
                    SLC35F2_multiplier=shifts["SLC35F2"],
                    surface_u=r["surface_slc35f2_u"],
                    imported_q_pmol=r["imported_q_pmol"],
                    exported_q_pmol=r["exported_q_pmol"],
                    q_error_pmol=r["well_error_pmol"],
                    min_physical=r["min_physical"],
                    carbon_error_pmol=r["carbon_error_pmol"],
                )
            )
    return data


def points(data):
    z = {(r["oxygen"], r["time_h"]): r for r in data}
    out = []
    for v in observed():
        if v["arm"] != "a" or (v["oxygen"], v["time_h"]) not in z:
            continue
        r = z[v["oxygen"], v["time_h"]]
        key = OUTCOMES[v["panel"]]
        out.append(
            dict(
                scenario=r["scenario"],
                endpoint=key,
                **v,
                predicted=r[key],
                error=r[key] - v["observed"],
                fitted=v["oxygen"] == 21
                and v["time_h"] == 24
                and v["panel"] == "B"
                and r["scenario"] != "intact",
            )
        )
    return out


def metrics(pts):
    out = []
    for tag, o, key in dict.fromkeys((r["scenario"], r["oxygen"], r["endpoint"]) for r in pts):
        z = [r for r in pts if r["oxygen"] == o and r["endpoint"] == key and r["scenario"] == tag]
        # Apply the same exclusion to every competing law.
        z = [r for r in z if not (o == 21 and r["time_h"] == 24 and key == "Q_fraction")]
        score = native([r["predicted"] for r in z], [r["observed"] for r in z])
        out.append(
            dict(
                scenario=tag,
                oxygen=o,
                endpoint=key,
                **score,
                mae_low=mean(max(0.0, abs(r["error"]) - r["read"]) for r in z),
                mae_high=mean(abs(r["error"]) + r["read"] for r in z),
            )
        )
    return out


def experiment(dest=DEST):
    starts = {o: prepare("late", o)["a"] for o in (21, 7)}
    params, rows, pts = [], [], []
    for tag in SCHEDULES:
        resp = law(tag, fit(starts[21], tag))
        params.append(dict(scenario=tag, **asdict(resp)))
        for o, pre in starts.items():
            z = profile(pre, o, tag, resp)
            rows += z
            pts += points(z)
        print(tag, resp.late_tgt, [round(r["mae"], 4) for r in metrics(pts)[-4:]], flush=True)
    write(dest / "parameters.csv", params)
    write(dest / "profiles.csv", rows)
    write(dest / "points.csv", pts)
    write(dest / "metrics.csv", metrics(pts))
    write_json(
        dest / "basis.json",
        dict(
            source="https://doi.org/10.1093/nar/23.13.2488",
            scope="Fig 1, fresh arm a. 300 nM free q with medium renewal at 48 h of q-free growth. No aged-medium endpoints used here. "
            "Both oxygen results had already been viewed. This is a retrospective comparison.",
            fit="Except for intact, solve one late TGT fraction per model on 21% O2 24 h Q occupancy. Omit this point from all occupancy errors. "
            "The first hour was informed by the residual and a local two-parameter inversion at 21% 1 h (~0.54 available TGT, ~6.43× carrier). "
            "Use 0.5 and 1.75/0.3 as rounded hypotheses. The 2 h peak and slower occupancy motivated separate event times. "
            "Do not count these decisions as out-of-sample predictions. Apply unchanged to the 7% curve.",
            alternatives="Compare no pulse, both activities, each alone, simultaneous 1 h and 2 h switches, 0.4 and 0.6 early TGT and original intact. "
            "No extra medium renewal or dose. The carrier gain multiplies SLC35F2-dependent entry only.",
            precision="Readout ranges move markers independently by stated digitization limits. These are not experimental confidence intervals. "
            "Whole-cell extract concentration and family-weighted occupancy are assumptions. Alternative conventions in profiles.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
