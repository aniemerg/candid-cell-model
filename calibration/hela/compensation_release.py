"""Score two incompatible/partial acidification readouts without hiding either."""

from itertools import product
import json
from pathlib import Path
import sys

from .compensation import LOCK
from .measures import DATA, OUT, digest, read, write, write_json

DEST = OUT / "compensation"
OBS = DATA / "compensation"


def contrast(study, kind, base, cap, blank=(0, 0), *, reserve=False, subtract=True, status):
    def ratio(b, c, h):
        return (b + c if reserve else c - h) / (b - h)

    def bounds(z):
        return z[0] - z[1], z[0] + z[1]

    sensitivity = [ratio(*vals) for vals in product(*map(bounds, (base, cap, blank)))]
    return dict(
        study=study,
        case=kind,
        base=base[0],
        reported=cap[0],
        blank=blank[0] if blank[0] else None,
        subtract=int(subtract),
        observed=ratio(base[0], cap[0], blank[0]),
        low=min(sensitivity),
        high=max(sensitivity),
        status=status,
    )


def released():
    mogt = {
        r["panel"]: (float(r["mean"]), float(r["reading_error"]))
        for r in read(OBS / "mogt_fig5_nt.csv")
    }
    meth = read(OBS / "methoxy_fig7a_vehicle.csv")

    def peak(phase):
        return max(
            (float(p["ecar_mph_min"]), float(p["reading_error_mph_min"]))
            for p in meth
            if p["phase"] == phase
        )

    b = read(OBS / "blank_estimate.csv")[0]
    blank = (float(b["mpH_min"]), float(b["allowance"]))
    return [
        contrast(
            "mOGT",
            "reported_capacity",
            mogt["5B"],
            mogt["5C"],
            status="primary, different dot counts and conflicting reserve panel",
        ),
        contrast(
            "mOGT",
            "implied_capacity",
            mogt["5B"],
            mogt["5D"],
            reserve=True,
            status="diagnostic implied by reserve, conflicts with reported capacity",
        ),
        contrast(
            "methoxy",
            "raw_peaks",
            peak("glucose"),
            peak("oligomycin"),
            subtract=False,
            status="direct sensitivity, no blank",
        ),
        contrast(
            "methoxy",
            "line_estimate",
            peak("glucose"),
            peak("oligomycin"),
            blank,
            status="primary estimand with obscured blank estimated from connector",
        ),
    ]


def scores(metrics):
    rows = []
    for z in released():
        for r in metrics:
            if (
                r["study"] != z["study"]
                or int(r["correct_blank"]) != z["subtract"]
                or not r["ratio"]
            ):
                continue
            p = float(r["ratio"])
            main = r["observable"] == "mct" and r["basis"] == (
                "protein" if z["study"] == "mOGT" else "well"
            )
            a = z["observed"]
            rows.append(
                dict(
                    study=z["study"],
                    case=z["case"],
                    scenario=r["scenario"],
                    observable=r["observable"],
                    basis=r["basis"],
                    matching_mapping=int(main),
                    observed=a,
                    low=z["low"],
                    high=z["high"],
                    predicted=p,
                    bias=p - a,
                    abs_error=abs(p - a),
                    no_change_error=abs(a - 1),
                    outside=max(0, z["low"] - p, p - z["high"]),
                    correct_direction=int((p - 1) * (a - 1) > 0),
                )
            )
    return rows


def release(dest=DEST):
    f = json.loads((LOCK / "settings.json").read_text())
    for x in ("metrics", "predictions"):
        if f[x + "_sha256"] != digest(LOCK / (x + ".csv")):
            raise ValueError("Check frozen " + x)
    points = released()
    write(dest / "observed.csv", points)
    out = scores(read(LOCK / "metrics.csv"))
    write(dest / "scores.csv", out)
    write_json(
        dest / "context.json",
        dict(
            sources=f["sources"],
            primary=f["primary"],
            baseline=f["baseline"],
            role="Two conditional transfers. The experimental outcome is extracellular acidification. "
            "The primary modeled proxy is net MCT lactate and pyruvate export. "
            "A buffer calibration, cellular CO2 and non-glycolytic proton handling are missing.",
            interpretation="Use mOGT Fig 5C/B as printed. Fig 5D and C cannot be reconciled via the "
            "published definition. Do not select the favorable value. Methoxy Fig 7A direct "
            "comparison uses uncorrected peaks. Primary blank correction needs the obscured "
            "last pre-glucose value. Its separate estimate assumes a straight blue line at "
            "the preceding sampling point. No point estimate is definitive.",
            intervals="Coordinate-reading sensitivity from the extremes of paired quantities. "
            "The mOGT SE and Methoxy upper caps are retained in data. No study pooling, "
            "statistical precision, absolute ECAR or glycolytic ATP inference.",
        ),
    )
    for r in out:
        if r["matching_mapping"] and r["scenario"] in (f["primary"], f["baseline"]):
            print(
                r["study"],
                r["case"],
                r["scenario"],
                *(round(r[k], 4) for k in ("observed", "predicted", "abs_error")),
            )


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
