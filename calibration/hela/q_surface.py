"""Can one surface carrier law support both the pulse and late q and Q?

The shared cell and the time-dependent alternative use identical
biochemical, growth and loss coefficients except for SLC35F2 activity.
Early tRNA starts are observed. There is no reset after a dose.
"""

from dataclasses import replace
from pathlib import Path
from statistics import mean, median
from math import log2
import sys

from runs.hela import shared
from . import q_salvage
from runs.hela.cell import CellConfig, Cell, s
from runs.hela.preparations import PREPARATIONS
from .retention_grid import DOSE
from .retention_score import parsed
from .qdata import DOSES, TIMES, LABELS, assays
from .measures import OUT, write, write_json, first_cross

DEST = OUT / "q_surface"
SCENARIOS = ("constant", "traffic", "fast", "feedback", "weaker", "stronger", "slow")
TIMES_LATE = (0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 24.0, 36.0, 48.0)


def projected(
    tag,
    form,
    d,
    cells,
    *,
    start=None,
    times=TIMES_LATE,
    rtol=2e-7,
    genotype="WT",
    exit_fraction=None,
):
    well = s.Exposure(
        base_nm=d if form == "q" else 0.0,
        nucleoside_nm=d if form == "Q" else 0.0,
        initial_cells=cells,
        genotype=genotype,
    )
    base = CellConfig(well=well, start_fractions=tuple(start) if start is not None else (0.0,) * 6)
    cfg = q_salvage.apply(shared.configure(base), tag)
    if exit_fraction is not None:
        cfg = replace(cfg, kinetics=cfg.kinetics.partition_exit(exit_fraction))
    c = Cell(cfg)
    rows = c.integrate(times, rtol=rtol).rows()
    out = []
    for r in rows:
        slc = r["surface_slc35f2_u"] * c.context.copies_per_u
        total = r["SLC35F2_chains"]
        out.append(
            dict(
                scenario=tag,
                study="zhang" if start is not None else "burtnyak",
                form=form,
                dose_nM=d,
                genotype=genotype,
                time_h=r["time_h"],
                cells=r["cells"],
                slc_surface=slc,
                slc_other=total - slc,
                surface_fraction=slc / total if total else None,
                medium_q_pmol=r["medium_q_pmol"],
                medium_Q_pmol=r["medium_Q_pmol"],
                cytosol_q_pmol=r["cytosol_q_pmol"],
                cytosol_Q_pmol=r["cytosol_Q_pmol"],
                cytosol_Q5MP_pmol=r["cytosol_Q5MP_pmol"],
                bound_pmol=r["bound_pmol"],
                **{"fraction_" + g: r["fraction_" + g] for g in LABELS},
                energy_charge=r["energy_charge"],
                translation_aa_s=r["translation_aa_s"],
                q_error_pmol=r["well_error_pmol"],
                energy_error_fmol=r["energy_error_fmol"],
                min_physical=r["min_physical"],
                min_protein_u=r["min_protein_u"],
            )
        )
        if exit_fraction is not None:
            out[-1].update(
                exit_fraction=exit_fraction,
                **{
                    k: r[k]
                    for k in (
                        "unrecovered_q_pmol",
                        "imported_q_pmol",
                        "exported_q_pmol",
                        "retired_glycosides_pmol",
                        "removed_q_pmol",
                    )
                },
            )
    return out


def trial(tag, rtol=2e-7, *, late_cells=None, early_cells=250000.0, exit_fraction=None):
    obs = assays()
    late_cells = late_cells or PREPARATIONS["common"].initial_cells
    records = [r for r in parsed() if r["genotype"] == "WT"]
    data, points, timing = [], [], []

    def add(category, form, d, t, field, y, p):
        points.append(
            dict(
                scenario=tag,
                category=category,
                form=form,
                dose_nM=d,
                time_h=t,
                readout=field,
                observed=y,
                predicted=p,
                error=p - y,
                log_error=log2(p / y) if y > 0 and p > 0 else None,
            )
        )

    for i, d in enumerate(DOSES):
        z = projected(
            tag,
            "q",
            d,
            early_cells,
            start=obs.initial[i],
            times=TIMES,
            rtol=rtol,
            exit_fraction=exit_fraction,
        )
        data += z
        for j, g in enumerate(LABELS[:4]):
            k = "fraction_" + g
            for idx, r in enumerate(z):
                if idx:
                    add("pulse", "q", d, r["time_h"], k, obs.measured[i, j, idx], r[k])
            a, b = [
                first_cross(TIMES, seq)["crossing_h"]
                for seq in (obs.measured[i, j], [r[k] for r in z])
            ]
            timing.append(
                dict(
                    scenario=tag,
                    gene=g,
                    dose_nM=d,
                    observed_h=a,
                    predicted_h=b,
                    error_h=b - a if a is not None and b is not None else None,
                )
            )
    for form in ("q", "Q"):
        for d in DOSE:
            z = projected(tag, form, d, late_cells, rtol=rtol, exit_fraction=exit_fraction)
            data += z
            for r in records:
                if r["form"] == form and r["dose_nM"] == d:
                    k = r["readout"]
                    add(r["category"], form, d, 48, k, r["observed"], z[-1][k])
    return data, points, timing


def summary(points):
    rows = []
    for tag in dict.fromkeys(r["scenario"] for r in points):
        for label in ("pulse", "asn", "gel", "medium", "cytosol"):
            for form in ("q",) if label in ("pulse", "asn") else ("all", "q", "Q"):
                z = [
                    r
                    for r in points
                    if r["scenario"] == tag
                    and (form == "all" or r["form"] == form)
                    and (
                        r["category"] == label
                        or (
                            label == "asn"
                            and r["category"] == "pulse"
                            and r["dose_nM"] == 10
                            and r["readout"] == "fraction_Asn"
                        )
                    )
                ]
                pos = [abs(r["log_error"]) for r in z if r["log_error"] is not None]
                rows.append(
                    dict(
                        scenario=tag,
                        endpoint=label,
                        form=form,
                        n=len(z),
                        mae=mean(abs(r["error"]) for r in z),
                        bias=mean(r["error"] for r in z),
                        worst=max(abs(r["error"]) for r in z),
                        positive_pairs=len(pos),
                        median_abs_log2=median(pos) if len(pos) == len(z) else None,
                    )
                )
    return rows


def experiment(dest=DEST):
    data, pairs, timing = [], [], []
    for tag in SCENARIOS:
        z, p, t = trial(tag)
        data += z
        pairs += p
        timing += t
        print(
            tag,
            *(
                f"{r['endpoint']}={r['mae']:.5g}"
                for r in summary(p)
                if r["form"] == "all" or r["endpoint"] in ("pulse", "asn")
            ),
            flush=True,
        )
        write(dest / "profiles.csv.gz", data)
        write(dest / "points.csv", pairs)
        write(dest / "timing.csv", timing)
        write(dest / "metrics.csv", summary(pairs))
    write_json(
        dest / "basis.json",
        dict(
            pulse="https://doi.org/10.1261/rna.075556.120",
            late="https://doi.org/10.1073/pnas.2425364122",
            stage="Development. The time courses, late dose series and their errors were known before this comparison. "
            "All candidates use the common cell, buffered carbon, 2 mL and the reported nominal initial doses. "
            "Initial counts remain assumed. 250000 for Zhang, 543243.1955 for Burtnyak. No refitting, no adjustment by dose.",
            contrast="Mobile surface carrier (traffic) versus the shared cell (constant). Fast and slow hold the carrier speed at 1.75 or 0.3 times reference. "
            "Only the SLC35F2 route changes. Weaker and stronger vary the extra saturated redistribution rate by 0.5 or 2. "
            "Feedback uses inverse attenuation from intracellular q plus Q instead. No mechanism is established by localization.",
            metrics="MAE in fractions or pmol per well. Keep zero gel observations. No log errors on nonpositive measurements or predictions. "
            "Medium, cytosol and gels are distinct. Low-dose Asn is a subset of the 72 measurements. These comparisons share inputs.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
