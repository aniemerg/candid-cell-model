"""Freeze the gene-specific response in Wang et al. (GSE141941)."""

from dataclasses import replace
import json
from pathlib import Path
import sys

from runs.hela import hypoxia
from runs.hela.cell import Cell
from .hypoxia_transfer import configure, matched
from .measures import DATA, OUT, FROZEN, digest, write, write_json

LOCK = FROZEN / "onset"
TIMES = (0.0, 1.0, 3.0, 6.0, 12.0, 18.0, 24.0)
TAGS = {
    "oxygen": (0.0, 0.0),
    "step": (1.0, 0.0),
    "onset": (1.0, hypoxia.ONSET_H),
    "half": (0.5, 0.0),
    "half_onset": (0.5, hypoxia.ONSET_H),
    "fast": (1.0, 0.60),
    "slow": (1.0, 0.90),
}


def trajectory(tag, o2, *, rtol=2e-7):
    cfg, u = configure("GEO", "assay", o2)
    # Wang uses DMEM + 10% FBS, the same unknown formulation caveat as GSE186370.
    # Keep medium buffered to avoid guessing culture size and feeding times.
    u = replace(u, oxygen_mM=0.2 * o2 / 21.0)
    c = Cell(cfg)
    if tag != "oxygen":
        power, tau = TAGS[tag]
        u = hypoxia.response(c, u, power=power, tau=tau)
    return c.integrate(TIMES, u, rtol=rtol).rows()


def forecast(folder=LOCK):
    training = OUT / "onset" / "fit.json"
    if json.loads(training.read_text())["selected"]["tau_h"] != hypoxia.ONSET_H:
        raise ValueError("Training and runnable induction parameters differ")
    b = trajectory("oxygen", 20)
    genes = []
    system = []
    for tag in TAGS:
        low = trajectory(tag, 1)
        d, s = matched("Wang", tag, b, low)
        genes += d
        system += s
        print(
            tag,
            "HK2, 1 to 24 h",
            *(round(float(r["mrna_ratio"]), 3) for r in d if r["gene"] == "HK2"),
        )
    write(folder / "predictions.csv.gz", genes)
    write(folder / "system.csv", system)
    write_json(
        folder / "settings.json",
        dict(
            study="https://doi.org/10.1080/15476286.2020.1804697",
            series="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141941",
            design="One normoxia library and input RNA-seq after 6, 12, 24 h of 1% O2 in HeLa. Exclude m6A immunoprecipitates. "
            "Use relative FPKM against normoxia for every uniquely matched positive pair. No offsets. Record coverage. Unknown global RNA shifts.",
            condition="DMEM and 10% FBS. Assume buffered 25 mM glucose, 2 mM Gln, no pyruvate. 0.2 mM scaled by nominal oxygen percentage over 21. "
            "Control simulated at 20% for each sample. A single control measurement supplies all denominators.",
            primary="onset",
            reference="step",
            tau_h=hypoxia.ONSET_H,
            alternatives=TAGS,
            readout="Mean absolute log2 error at each time pooled over all matched genes, then equal weight to the three times. "
            "Show centered sensitivity, the pre-existing glycolysis panel, and zero log change. Each later readout reuses the same genes and control.",
            role="Independent time course. Method and available time points known, assay values sequestered before committing these forecasts. "
            "GSE186370 1 h and 24 h now both development. The aim is to transfer RNA induction kinetics, not protein levels.",
            source_sha256="b6b8c7c5d57aac75ec3ac68dc0f55b1610dad89517fe6c5b745d8bbca3a54800",
            training_sha256=digest(training),
            prediction_sha256=digest(folder / "predictions.csv.gz"),
            input_sha256={k: digest(DATA / f"hypoxia/rna_{k}h.csv") for k in (1, 24)},
        ),
    )


if __name__ == "__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv) > 1 else LOCK)
