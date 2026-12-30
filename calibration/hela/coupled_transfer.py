"""Re-evaluate the reduced-model dose forecasts with the connected cell."""

from dataclasses import replace

import numpy as np

from runs.hela.cell import Cell, CellConfig, Condition, s
from runs.hela.preparations import PREPARATIONS
from .measures import OUT, native, read, write, write_json
from .retention_grid import DOSE
from .retention_score import parsed, metric
from .qdata import DOSES, LABELS, TIMES, assays


def run(output=OUT):
    folder = output / "coupled_transfer"
    matches, stats, summaries, profiles = [], [], [], []
    records = [r for r in parsed() if r["genotype"] == "WT"]
    reduced = {
        (r["form"], int(r["dose_nM"]), r["readout"]): float(r["predicted"])
        for r in read(OUT / "retention_score/matched.csv")
        if r["mode"] == "full" and r["strategy"] == "separate"
    }
    obs = assays()
    for name, prep, glucose, finite in (
        ("reference", "reference", 10.0, False),
        ("late", "late", 10.0, False),
        ("batch10", "late", 10.0, True),
        ("batch25", "late", 25.0, True),
    ):
        for form in ("q", "Q"):
            for d in DOSE:
                cfg = PREPARATIONS[prep].configure(
                    CellConfig(
                        well=s.Exposure(
                            base_nm=d if form == "q" else 0.0,
                            nucleoside_nm=d if form == "Q" else 0.0,
                        ),
                        finite_glucose=finite,
                        finite_organic_acids=finite,
                    )
                )
                c = Cell(cfg)
                run = c.integrate([0.0, 6.0, 12.0, 24.0, 36.0, 48.0], Condition(glucose_mM=glucose))
                rows = run.rows()
                a = rows[-1]
                for r in records:
                    if r["dose_nM"] != d or r["form"] != form:
                        continue
                    k = r["readout"]
                    matches.append(
                        dict(
                            model=name,
                            **r,
                            predicted=a[k],
                            residual=a[k] - r["observed"],
                            reduced_separate=reduced[form, d, k],
                        )
                    )
                for j in rows:
                    profiles.append(
                        dict(
                            model=name,
                            form=form,
                            dose_nM=d,
                            **{
                                k: j[k]
                                for k in (
                                    "time_h",
                                    "cells",
                                    "glucose_mM",
                                    "medium_lactate_mM",
                                    "energy_charge",
                                    "cyt_atp_fmol",
                                    "translation_aa_s",
                                    "fraction_His",
                                    "fraction_Asn",
                                    "medium_q_pmol",
                                    "medium_Q_pmol",
                                    "bound_pmol",
                                    "cytosol_q_pmol",
                                    "cytosol_Q_pmol",
                                    "cytosol_Q5MP_pmol",
                                    "well_error_pmol",
                                    "carbon_error_pmol",
                                    "min_physical",
                                    "min_energy_fmol",
                                    "min_metabolites_fmol",
                                )
                            },
                        )
                    )
        for group in ("gel", "cytosol", "medium"):
            m = [r for r in matches if r["model"] == name and r["category"] == group]
            pred, y, reference = [
                np.array([r[k] for r in m]) for k in ("predicted", "observed", "reduced_separate")
            ]
            stats.append(
                dict(
                    model=name,
                    group=group,
                    **native(pred, y),
                    capped=metric(group, pred, y).mean(),
                    reduced_delta=np.abs(pred - reference).mean(),
                    median_abs_log2=np.median(abs(np.log2(pred / y)))
                    if group != "gel" and (pred > 0.0).all()
                    else None,
                )
            )
        print(name, [(r["group"], round(r["mae"], 5)) for r in stats[-3:]], flush=True)
    early = []
    for name in ("pulse", "reference", "early", "common"):
        for j, dose in enumerate(DOSES):
            cfg = PREPARATIONS[name].configure(
                CellConfig(well=s.Exposure(base_nm=dose), start_fractions=tuple(obs.initial[j])),
                cells=250000.0,
            )
            rows = Cell(cfg).integrate(TIMES).rows()
            for i, label in enumerate(LABELS):
                for z, t in enumerate(TIMES[1:], 1):
                    y = obs.measured[j, i, z]
                    value = rows[z]["fraction_" + label]
                    early.append(
                        dict(
                            model=name,
                            dose_nM=dose,
                            hours=t,
                            species=label,
                            observed=y,
                            prediction=value,
                            error=value - y,
                        )
                    )
        for group in ("HN", "all"):
            m = [
                r
                for r in early
                if r["model"] == name and (group == "all" or r["species"] in LABELS[:2])
            ]
            summaries.append(
                dict(
                    model=name,
                    group=group,
                    **native([r["prediction"] for r in m], [r["observed"] for r in m]),
                )
            )
    for file, v in (
        ("medium", profiles),
        ("scores", stats),
        ("early", early),
        ("pulse_summary", summaries),
        ("matched", matches),
    ):
        write(folder / (file + ".csv"), v)
    write_json(
        folder / "interpretation.json",
        dict(
            purpose="Does the ranking from the fast physical chemistry survive expression, "
            "finite ATP and growth? These are replays on development data, no new predictive credit.",
            reference="q/Q reference culture .25M per 2 mL, 10 mM buffered glucose. "
            "Late starts 1M cells, 0.3× entry, 1.75× four tRNA pools. Batch10 and "
            "batch25 start like late, with finite glucose and monocarboxylates. "
            "Batch supply is a sensitivity. Exact glucose history not established.",
            caveats="No confluence, cell death, or pH response. Buffered oxygen. "
            "Batch extrapolation beyond depletion is particularly uncertain.",
            max_well_error_pmol=max(abs(r["well_error_pmol"]) for r in profiles),
            max_carbon_error_pmol=max(abs(r["carbon_error_pmol"]) for r in profiles),
            min_physical=min(
                min(r["min_physical"], r["min_energy_fmol"], r["min_metabolites_fmol"])
                for r in profiles
            ),
        ),
    )


if __name__ == "__main__":
    run()
