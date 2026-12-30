"""Predict HeLa glycolysis across glucose, glutamine and density shifts."""

from dataclasses import replace
from pathlib import Path
import sys

import numpy as np

from runs.hela import fuel, lower
from runs.hela.cell import Cell, CellConfig, Condition, s
from .pgk import NC, KD, RESIDUAL
from .measures import FROZEN, digest, write, write_json

LOCK = FROZEN / "pgk_transfer"
TIMES = np.arange(9, dtype=float)


def conditions():
    for g in (2.0, 4.0, 6.0, 8.0):
        yield "11", g, g, 2.0, 250000.0
    for q in (0.0, 1.0, 2.0):
        yield "12", q, 8.0, q, 250000.0
    for n in (12.0, 25.0, 45.0, 55.0):
        yield "13", n, 8.0, 2.0, n * 1e4


def options(n):
    w = s.Exposure(initial_cells=n, medium_ml=1.0)
    ref = CellConfig(
        well=w, lower_path=lower.Parameters(), finite_glucose=True, finite_organic_acids=True
    )
    revised = lower.storage_response(ref)
    full = fuel.responsive(revised)
    return dict(
        revised=revised,
        reference=ref,
        lumped=replace(ref, lower_path=None),
        joint=full,
        activated=lower.storage_response(full, effectors=True),
        buffered=replace(
            full,
            fuel=replace(full.fuel, finite=False),
            finite_glucose=False,
            finite_organic_acids=False,
        ),
    )


def simulate(cfg, g, q, z, *, rtol=2e-7):
    cell = Cell(cfg)
    tr = cell.integrate(
        TIMES, Condition(glucose_mM=g, glutamine_mM=q, activity=(("PGK1", z),)), rtol=rtol
    )
    series = []
    for r in tr.rows():
        n0 = cfg.well.initial_cells
        t = r["time_h"]
        navg = n0 * r["cell_hours"] / t if t else n0
        x = dict(
            time_h=t,
            cells=r["cells"],
            medium_glucose_mM=r["glucose_mM"],
            medium_lactate_mM=r["medium_lactate_mM"],
            medium_glutamine_mM=r.get("glutamine_mM"),
            carbon_error_pmol=r["carbon_error_pmol"],
            energy_error_fmol=r["energy_error_fmol"],
            nitrogen_error_pmol=r.get("nitrogen_error_pmol"),
            min_fmol=r["min_metabolites_fmol"],
        )
        for a, b in (("glucose", "glucose_net_pmol"), ("lactate", "lactate_out_pmol")):
            x[a] = r[b] / navg
            x[a + "_start"] = r[b] / n0
            x[a + "_end"] = r[b] / r["cells"]
            x[a + "_change_mM"] = r[b] / (1.0e6 * cfg.well.medium_ml)
        series.append(x)
    return series


def slope(series, k, end=6):
    return np.polyfit(TIMES[1 : end + 1], [r[k] for r in series[1 : end + 1]], 1)[0]


def forecast(folder=LOCK):
    curves, slopes = [], []
    cache = {}
    for panel, value, g, q, n in conditions():
        for name, cfg in options(n).items():
            head = dict(
                panel=panel,
                level=value,
                scenario=name,
                glucose_mM=g,
                glutamine_mM=q,
                initial_cells=n,
                medium_ml=cfg.well.medium_ml,
            )
            series = {}
            for cond, z in ((NC, 1.0), (KD, RESIDUAL)):
                key = (name, g, q, n, cond)
                if key not in cache:
                    cache[key] = simulate(cfg, g, q, z)
                series[cond] = cache[key]
                curves.extend(dict(**head, condition=cond, **r) for r in series[cond])
            for k in ("glucose", "lactate"):
                for end in (6, 8):
                    for basis in ("", "_start", "_end"):
                        a, b = (slope(series[u], k + basis, end) for u in (NC, KD))
                        slopes.append(
                            dict(
                                **head,
                                analyte=k,
                                end_h=end,
                                normalization=basis.strip("_") or "mean",
                                NC=a,
                                KD=b,
                                ratio=b / a if a else None,
                            )
                        )
        print(panel, value, "complete", flush=True)
    write(folder / "predictions.csv.gz", curves)
    write(folder / "slopes.csv", slopes)
    write_json(
        folder / "settings.json",
        dict(
            source="https://doi.org/10.1074/jbc.RA119.012312",
            role="Within-study transfer after Figs 8A and Table 1,2. Paper reports small effects. "
            "No ordinate values from Figs 11–13 used for selection. Related culture replicates may overlap.",
            primary="revised on 11 and 13, joint on 12 because it has a glutamine input",
            design="Initial 8 mM glucose, 2 mM glutamine, 250k cells per mL in 1 mL except "
            "named axis. Treat density labels as ×10^4 cells at assay start per well. "
            "Actual volume and timing of density measurement unknown. No additional density feedback. "
            "PGK activity from siPGK1/NC HeLa lysate ratio. Revised uses 10% intracellular activity "
            "and removes effective FBP inhibition. Joint includes Choe initial adenylates, ATP feedback "
            "and shared glutamine. All finite except buffered. No impact of transfection on other transcripts.",
            score="Glucose and lactate cumulative µmol per million if legible. Primary comparison "
            "siPGK1/NC relative rates in identical nutrient or density conditions. Use the ratio of "
            "plotted bars if a common reference was used for a group. Model linear slope with free "
            "intercept through 1–6 h or actual integer hours plotted. Compare no effect, previous PGK "
            "and lumped. Absolute NC changes across doses separately if identifiable. Cell divisor "
            "interval mean, sensitivity to start/end normalized. No pooling of trajectory and bars.",
            slopes_sha256=digest(folder / "slopes.csv"),
            predictions_sha256=digest(folder / "predictions.csv.gz"),
        ),
    )


if __name__ == "__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv) > 1 else LOCK)
