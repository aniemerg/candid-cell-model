"""Rauter Fig 2a/e, cytosolic and mitochondrial ATP sensor during withdrawal."""

from dataclasses import replace

import numpy as np

from runs.hela.cell import Cell, CellConfig, Condition, ENERGY, en
from .measures import FROZEN, digest, write, write_json

LOCK = FROZEN / "energy_transfer"
KINDS = ("cyt", "matrix")
# Imamura et al., doi:10.1073/pnas.0904764106. Purified AT1.03 at 37 °C,
# Hill exponent 2.1 and ~2.3-fold dynamic range. The Kd adjustment below
# is an illustrative interpolation of their fivefold per 10°C observation.
# No temperature-dependent change in enzyme activity in these scenarios.
OPTICS = {
    "heated": (3.3, 2.3),
    "prior": (0.66, 2.3),
    "ambient": (3.3 * 5 ** (-1.4), 2.3),
    "short": (3.3, 1.5),
    "large": (3.3, 3.0),
}


def variants():
    cfg = CellConfig()
    bio = cfg.metabolism
    return dict(
        nominal=cfg,
        original=replace(cfg, metabolism=None),
        no_store=replace(
            cfg, metabolism=replace(bio, initial_glycogen_pg=0.0, fed_glycogen_pg=0.0)
        ),
        starved=replace(cfg, metabolism=replace(bio, initial_glycogen_pg=0.17)),
        no_channel=replace(cfg, matrix_hk=0.0),
        half_channel=replace(cfg, matrix_hk=0.5),
        slower_release=replace(
            cfg, metabolism=replace(bio, mobilization_fmol_s=bio.mobilization_fmol_s / 4.0)
        ),
        larger_reserve=replace(cfg, energy=replace(cfg.energy, reserve_seconds=1800.0)),
        smaller_reserve=replace(cfg, energy=replace(cfg.energy, reserve_seconds=60.0)),
    )


def simulate(cfg, end=3600, step=10, pre=300):
    c = Cell(cfg)
    baseline = c.integrate([0.0, pre / 3600.0], Condition(glucose_mM=10.0))
    seconds = np.arange(0.0, end + step, step, dtype=float)
    run = baseline.continue_with((seconds + pre) / 3600.0, Condition(glucose_mM=0.0))
    j = run.states[:, ENERGY]
    cyt, matrix = en._volumes(cfg.energy)
    return seconds, j[:, 0] / cyt, j[:, 3] / matrix, run


def sensor(values, kd, dynamic):
    r = np.array([en.atp_sensor_ratio(max(0.0, x), kd, 2.1, dynamic) for x in values])
    return r / r[0]


def forecast(folder=LOCK):
    series, summary = [], []
    for model, cfg in variants().items():
        t, a, b, run = simulate(cfg)
        for compartment, mM in zip(KINDS, (a, b), strict=True):
            record = {key: sensor(mM, *optics) for key, optics in OPTICS.items()}
            y = record["heated"]
            summary.append(
                dict(
                    model=model,
                    compartment=compartment,
                    atp_mM=mM[0],
                    max_relative=y.max(),
                    peak_s=t[y.argmax()],
                    at_10min=y[60],
                    at_30min=y[180],
                    at_60min=y[-1],
                    final_atp_mM=mM[-1],
                )
            )
            series.extend(
                dict(
                    model=model,
                    compartment=compartment,
                    seconds=s,
                    atp_mM=mM[i],
                    **{k: curve[i] for k, curve in record.items()},
                )
                for i, s in enumerate(t)
            )
        print(model, *(round(r["at_60min"], 4) for r in summary[-2:]), flush=True)
    write(folder / "prediction.csv.gz", series)
    write(folder / "endpoints.csv", summary)
    write_json(
        folder / "settings.json",
        dict(
            source="https://doi.org/10.3390/cells9102311",
            assay="HeLa Rauter 2020 Fig 2a cytoplasm, Fig 2e mitochondria. 5 min 10 mM glucose, "
            "then 60 min no glucose. No exogenous alternative glucose or glutamine supplied. "
            "Initial replete stocks and 5 min endogenous respiratory reserve. "
            "Skip subsequent 2-DG addition (requires transport, phosphorylation, trapping).",
            comparison="Pre-withdrawal R0 is an observed nuisance scale. Divide measured trace "
            "by mean before switch. Compare mean R/R0 after switch until just before "
            "2-DG, averaging compartments equally. MAE, RMSE, signed residual, initial "
            "peak, late response, half-fall time if defined. Also compare flat R/R0=1. "
            "One series per compartment, no inference from serial points.",
            primary="nominal",
            primary_optics="heated",
            kd_mM_and_dynamic_range=OPTICS,
            unknown="Imaging temperature, in-cell Rmax/Rmin, MgATP fraction and intracellular "
            "history are unresolved. 37°C assumed for the principal optical transform. "
            "Other optical cases do not model a thermal effect on metabolism.",
            exposure="Qualitative decrease, captions, sample counts and axes exposed. "
            "No curve heights used. ATP transport parameters informed by Depaoli.",
            prediction_sha256=digest(folder / "prediction.csv.gz"),
        ),
    )


if __name__ == "__main__":
    forecast()
