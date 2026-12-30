"""Compare oxygen fluxes. Keep basal, ATP-linked and leak definitions distinct."""

import json
from pathlib import Path
import sys
from collections import defaultdict

from .measures import DATA, OUT, native, write, write_json, read, digest
from .q_respiration import LOCK

DEST = OUT / "q_respiration"
SOURCE = DATA / "q_respiration"
KEY = {"C": "basal_pmol_s_million", "D": "leak_pmol_s_million", "E": "sensitive_pmol_s_million"}


def observed():
    return {
        (r["panel"], 0 if r["condition"] == "q_minus" else 1000): {
            k: float(r[k]) for k in ("mean", "sd_approx", "pixel_halfwidth")
        }
        for r in read(SOURCE / "fig3_cde.csv")
    }


def compare(rows):
    data = observed()
    levels, ratios, summary = [], [], []
    by_case = defaultdict(dict)
    for r in rows:
        by_case[r["scenario"]][int(float(r["dose_nM"]))] = r
    for tag, p in by_case.items():
        cde = []
        for panel, key in KEY.items():
            vals = [data[panel, d] for d in (0, 1000)]
            y = [r["mean"] for r in vals]
            err = [r["pixel_halfwidth"] for r in vals]
            z = [float(p[d][key]) for d in (0, 1000)]
            for i, d in enumerate((0, 1000)):
                obs = vals[i]
                cde.append(
                    dict(
                        scenario=tag,
                        panel=panel,
                        readout=key,
                        dose_nM=d,
                        observed=y[i],
                        approximate_sd=obs["sd_approx"],
                        read_error=err[i],
                        predicted=z[i],
                        residual=z[i] - y[i],
                    )
                )
            ratio = z[0] / z[1] if z[1] else None
            ratios.append(
                dict(
                    scenario=tag,
                    panel=panel,
                    readout=key,
                    observed=y[0] / y[1],
                    low=(y[0] - err[0]) / (y[1] + err[1]),
                    high=(y[0] + err[0]) / (y[1] - err[1]),
                    predicted=ratio,
                    abs_error=abs(ratio - y[0] / y[1]) if ratio is not None else None,
                    no_change_error=abs(1 - y[0] / y[1]),
                )
            )
        levels += cde
        for group in ("CD", "C", "D", "E"):
            select = [r for r in cde if r["panel"] in group]
            summary.append(
                dict(
                    scenario=tag,
                    group=group,
                    **native([r["predicted"] for r in select], [r["observed"] for r in select]),
                )
            )
    return levels, ratios, summary


def save(folder, rows):
    for name, values in zip(("levels", "ratios", "scores"), compare(rows), strict=True):
        write(folder / (name + ".csv"), values)


def release(dest=DEST):
    h = json.loads((LOCK / "settings.json").read_text())
    if h["prediction_sha256"] != digest(LOCK / "predictions.csv"):
        raise ValueError("Changed forecast")
    save(dest, read(LOCK / "predictions.csv"))
    checks = []
    for dose in (0, 1000):
        c, d, e = (observed()[k, dose]["mean"] for k in "CDE")
        checks.append(
            dict(
                dose_nM=dose,
                basal=c,
                leak=d,
                ATP_linked=e,
                residual=c - d - e,
                raw_fraction=d / c,
                mitochondrial_fraction=d / (d + e),
            )
        )
    write(dest / "fractions.csv", checks)
    write_json(
        dest / "context.json",
        dict(
            source=h["source"],
            primary=h["primary"],
            role="Numerical transfer before fitting. Now development for oxygen coupling. "
            "Compare C and D at ±q, E secondary. Use pmol O2/s/10^6 cells. Measurement "
            "scatter and coordinate resolution are separate and not pooled.",
            interpretation="C − D − E is positive in both arms. Nonmitochondrial respiration "
            "could explain part of this difference. The model has no nonspecific oxygen "
            "flux. The sum D + E as mitochondrial respiration is an assumption, carried "
            "into a sensitivity using D / C. These intact rates do not measure ATP/O.",
        ),
    )
    print(checks)


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
