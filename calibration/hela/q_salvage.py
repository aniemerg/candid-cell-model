"""Transfer two q/Q delivery laws to Hung Fig 4H/I without a new fit.

The six quantified markers and 24 h exposure are in data/hung. A fitted
effective count from the original KO contrast is used identically in all
new runs. The three knockout observations are development. WT gives a
conditional diagnostic after the published outcomes have already been seen.
"""

from pathlib import Path
import sys
from runs.hela import q_surface, shared
from runs.hela.cell import Cell, CellConfig, s
from runs.hela.preparations import PREPARATIONS, CONVERSION, conversion
from .measures import DATA, OUT, native, read, write, write_json

DEST = OUT / "q_salvage"
TAGS = ("hung", "shared", "phosphorylation", "return", "base_fast", "fast", "specific")
ENDPOINTS = {
    "nucleotide": ("QNG1_KO", "cytosol_Q5MP_pmol"),
    "ko": ("QNG1_KO", None),
    "wt": ("WT", None),
}


def configure(tag, genotype):
    if tag not in TAGS:
        raise ValueError(tag)
    well = s.Exposure(
        base_nm=0.0,
        nucleoside_nm=250.0,
        genotype=genotype,
        medium_ml=2.0,
        initial_cells=PREPARATIONS["common"].initial_cells,
    )
    return apply(shared.configure(CellConfig(well=well)), tag)


def apply(cfg, tag):
    if tag == "specific":
        return q_surface.apply(conversion(cfg, "hung"), "base_fast")
    if tag in CONVERSION:
        return conversion(cfg, tag)
    return q_surface.apply(cfg, "constant" if tag == "shared" else tag)


def trial(tag, rtol=2e-7):
    obs = read(DATA / "hung/lcms.csv")
    ref = {
        (r["genotype"], r["key"]): r
        for r in read(OUT / "hung/other_bars.csv")
        if r["scenario"] == "primary"
    }
    result = []
    trajectories = {}
    for g in ("WT", "QNG1_KO"):
        cfg = configure(tag, g)
        z = Cell(cfg).integrate((0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 24.0), rtol=rtol).rows()
        trajectories[g] = z
        for v in obs:
            if v["genotype"] != g:
                continue
            field = v["compartment"] + "_" + v["form"] + "_pmol"
            old = ref[g, field]
            if (
                float(v["reported_pmol"]) != float(old["measured_pmol"])
                or float(v["Q_nm"]) != 250
                or float(v["time_h"]) != 24
            ):
                raise ValueError(field)
            result.append(
                dict(
                    scenario=tag,
                    genotype=g,
                    field=field,
                    analyte=v["form"],
                    compartment=v["compartment"],
                    observed=float(v["reported_pmol"]),
                    width=float(v["two_pixel_pmol"]),
                    reference=float(old["predicted_pmol"]),
                    predicted=z[-1][field],
                    error=z[-1][field] - float(v["reported_pmol"]),
                )
            )
    return trajectories, result


def group(records, key):
    g, k = ENDPOINTS[key]
    return [r for r in records if r["genotype"] == g and (k is None or k == r["field"])]


def experiment(dest=DEST):
    metrics, points, profiles = [], [], []
    for tag in TAGS:
        by, records = trial(tag)
        points += records
        for g, z in by.items():
            for r in z:
                profiles.append(
                    dict(
                        scenario=tag,
                        genotype=g,
                        **{
                            k: r[k]
                            for k in (
                                "time_h",
                                "cells",
                                "cytosol_q_pmol",
                                "cytosol_Q_pmol",
                                "cytosol_Q5MP_pmol",
                                "medium_q_pmol",
                                "medium_Q_pmol",
                                "imported_Q_pmol",
                                "exported_Q_pmol",
                                "released_R5P_pmol",
                                "ATP_to_ADP_pmol",
                                "bound_pmol",
                                "well_error_pmol",
                                "energy_error_fmol",
                                "min_physical",
                            )
                        },
                    )
                )
        for key in ENDPOINTS:
            rows = group(records, key)
            for col, label in (("predicted", tag), ("reference", "original")):
                if label == "original" and tag != TAGS[0]:
                    continue
                m = native([r[col] for r in rows], [r["observed"] for r in rows])
                metrics.append(dict(scenario=label, endpoint=key, **m))
        print(tag, *(round(r["predicted"], 3) for r in records), flush=True)
    write(dest / "metrics.csv", metrics)
    write(dest / "points.csv", points)
    write(dest / "profiles.csv", profiles)
    write_json(
        dest / "basis.json",
        dict(
            study="https://doi.org/10.1093/nar/gkac1231 Fig 4H/I. WT and QNG1-KO HeLa, 250 nM Q, 24 h, 2 mL. Amounts in pmol per well.",
            design="Original is the primary archived estimate for a 250,000-cell inoculum. The new scenarios use the same active-cell physiology and common assumed count (543243.1955). "
            "That effective count and the 0.43376/h phosphorylation constant were inferred jointly from the knockout under another population law. Not a validation of either.",
            cases="Hung transfers the prior KO fit, with no Q return and 1.8/h q return. Shared uses 0.1/h phosphorylation, 0.2/h Q return and 0.9/h q return. "
            "Phosphorylation or return changes one group back. Fast and base_fast raise both or only q transport capacity by 75% in the shared model. Specific combines the prior KO law with faster transport only for q.",
            scope="No new fit. The knockout Q-5′MP comparison is a subset of the KO panel. Missing markers are left out, including WT Q-5′MP. "
            "Error bars here describe an estimated two-pixel reading range only. The uncertain upper caps are not used as SEM. All outcomes are known.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
