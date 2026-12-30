"""Use intact C–E to predict K and M without fitting any ATP values."""

from dataclasses import replace
from pathlib import Path
import sys

from runs.hela import q_oxygen as qo
from .measures import FROZEN, digest, write, write_json
from .q_respiration import DOSES, preparation, run
from .q_respiration_release import save

LOCK = FROZEN / "q_coupling"
KEYS = (
    "capacity",
    "fraction",
    "raw",
    "common",
    "absolute",
    "slower",
    "deep",
    "dense",
    "neutral",
    "weak",
    "reduced_yield",
    "reference",
)


def candidate(tag, dose):
    cfg, u = preparation(tag, dose)
    if tag == "reference":
        return cfg, u
    p = qo.Parameters(
        scale_capacity=tag != "fraction",
        use_total=tag == "raw",
        effect={"common": 0.0, "weak": 0.5}.get(tag, 1.0),
        atp_per_atom=2.3 if tag == "reduced_yield" else 2.5,
        reference_scale=qo.MITO[0] / (1000.0 * cfg.energy.oxygen_fmol_s)
        if tag == "absolute"
        else 1.0,
    )
    return replace(cfg, q_respiration=p), u


def forecast(folder=LOCK):
    rows = []
    for tag in KEYS:
        for dose in DOSES:
            cfg, u = candidate(tag, dose)
            z = run(tag, dose, cfg, u)
            rows.append(z)
        print(
            tag,
            *[
                round(rows[-2][k] / rows[-1][k], 4)
                for k in (
                    "basal_pmol_s_million",
                    "leak_pmol_s_million",
                    "substrate_ATP_per_O",
                    "ATP_well_pmol",
                )
            ],
            flush=True,
        )
    write(folder / "predictions.csv", rows)
    save(folder, rows)
    write_json(
        folder / "settings.json",
        dict(
            source="https://doi.org/10.3390/nu12030871",
            primary="capacity",
            baseline="reference",
            null="ratio 1",
            role="Fig 3C,D,E now development. Compare with numerical values in Fig 3K and M after freezing. "
            "Same paper. Qualitative direction known for the ATP/O result. M's molecular readout is "
            "uncertain without information on the number of metabolically active cells in the lysate.",
            model="Leak proxy D/(D+E) varies linearly with the unmarked fraction of the four tRNA "
            "families. O2 acceptance increases toward the observed (D+E) ratio with deficiency. "
            "Replaces Hu conditional residual. Basal model capacity in replete cells unchanged. "
            "The actual oxygen flux depends on adenylates and fuels. Use 2.5 ATP per O atom before "
            "the leak discount. The effective yield is also used for the intact mixture. "
            "No ATP or free energy is obtained by introducing the q variable alone.",
            score="q deficient / replete ATP/O using per-atom yields for K, whole-well ATP ratio for M. "
            "Per-cell ATP and protein-normalized concentrations as alternate luminescence mappings. "
            "Report K scale separately conditional on axis convention. The isolated mitochondrial "
            "experiment has glutamate plus malate and permeabilization. The mapping asks if losses "
            "from intact cells transfer. No absolute trace, ATP kinetics (L) or potential prediction.",
            controls="Constant response, relative capacity off, raw C denominator, lower yield, "
            "scaled absolute reference respiratory ceiling and plate condition sensitivities.",
            prediction_sha256=digest(folder / "predictions.csv"),
        ),
    )


if __name__ == "__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv) > 1 else LOCK)
