"""Try the transient Bagnall reporter signal after seeing the early Wang peaks.

All comparisons here are retrospective, including other known endpoints.
No per-gene peak times or heights are fitted. An imposed HIF response is a
working hypothesis for induced glycolytic transcripts, not a binding map.
"""

from pathlib import Path
import sys
from math import log2
from statistics import mean

from runs.hela import hif, hypoxia
from runs.hela.cell import Cell
from .hypoxia_transfer import configure, matched
from . import exchange, exchange_release, hypoxia_lysate, hypoxia_release, onset_release
from .measures import DATA, OUT, read, write, write_json

DEST = OUT / "hif"
TAGS = ("control", "full", "onset", "direct_hif", "hif", "entry")
T = (0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 18.0, 21.0, 24.0)
T_SILAC = T + (36.0, 48.0, 60.0, 72.0)
O2 = {"GEO": 20, "SILAC": 19, "Liu": 21}


def run(protocol, tag, oxygen, rtol=2e-7):
    cfg, u = configure(protocol, "assay", oxygen)
    if tag == "shared":
        from runs.hela import shared

        cfg = shared.configure(cfg)
        tag = "full"
    c = Cell(cfg)
    if oxygen == 1 and tag != "control":
        if tag in ("full", "onset"):
            u = hypoxia.response(c, u, tau=hypoxia.ONSET_H if tag == "onset" else 0.0)
        else:
            u = hypoxia.feedback(
                c,
                u,
                targets=hypoxia.UPPER if tag == "entry" else hypoxia.GLYCOLYSIS,
                delay_h=hypoxia.ONSET_H if tag != "direct_hif" else 0.0,
            )
    tr = c.integrate(T_SILAC if protocol == "SILAC" else T, u, rtol=rtol)
    rows = tr.rows()
    if protocol == "Liu":
        for end in (48.0, 72.0):
            tr = tr.continue_with([end], renew_carbon=True, rtol=rtol)
            rows += tr.rows()
    return rows


def fluxes(tag, oxygen, rows):
    return exchange.interval(tag, oxygen, rows[-2], rows[-1], rows[0]["cells"])


def compare(genes, flux, dest):
    geo = [r for r in genes if r["protocol"] == "GEO"]
    silac = [r for r in genes if r["protocol"] == "SILAC"]
    early = {
        r["gene"]: dict(fold=float(r["fold"]))
        for r in read(DATA / "hypoxia/rna_1h.csv")
        if r["eligible"] == "1"
    }
    selected = {
        r["gene"]: dict(fold=float(r["normalized_H_L"]))
        for r in read(DATA / "hypoxia/bousquet_s1.csv")
    }
    for name, rows, t, truth, key in (
        ("early", geo, 1, early, "mrna_ratio"),
        ("48h", silac, 48, hypoxia_lysate.observed(), "per_mass"),
        ("72h", silac, 72, selected, "per_mass"),
    ):
        hypoxia_release.score([r for r in rows if r["time_h"] == t], truth, key, dest, label=name)
    pairs = onset_release.evaluate(geo, onset_release.observations())
    detail, summary = onset_release.score(pairs)
    write(dest / "wang_points.csv", pairs)
    write(dest / "wang_times.csv", detail)
    write(dest / "wang_groups.csv", summary)
    sub = []
    for tag in TAGS:
        for panel in ("entry", "others", "other_glycolysis", "all"):
            same = [
                r
                for r in pairs
                if r["scenario"] == tag
                and (
                    panel == "all"
                    or (panel == "entry" and r["gene"] in hypoxia.UPPER)
                    or (panel == "others" and r["gene"] not in hypoxia.UPPER)
                    or (
                        panel == "other_glycolysis"
                        and r["glycolysis"]
                        and r["gene"] not in hypoxia.UPPER
                    )
                )
            ]
            for hours in (0, 6, 12, 24):
                z = [r for r in same if not hours or r["hours"] == hours]
                sub.append(
                    dict(
                        scenario=tag,
                        panel=panel,
                        hours=hours,
                        n=len(z),
                        mae=mean(abs(log2(r["predicted"] / r["measured"])) for r in z),
                    )
                )
    write(dest / "wang_entry.csv", sub)
    exchange_release.save(flux, dest)


def experiment(dest=DEST):
    proteins, details, flux = [], [], []
    for study, oxygen in O2.items():
        base = run(study, "control", oxygen)
        for tag in TAGS:
            low = run(study, tag, 1)
            if study == "Liu":
                for arm, rows in ((oxygen, base), (1, low)):
                    flux += fluxes(tag, arm, rows)
            d, z = matched(study, tag, base, low)
            proteins += d
            details += z
            print(study, tag, "energy", max(abs(r["energy_error_fmol"]) for r in z))
    write(dest / "transcript_protein.csv.gz", proteins)
    write(dest / "culture.csv.gz", details)
    compare(proteins, flux, dest)
    waveform = []
    for i in range(72 * 10 + 1):
        t = i / 10.0
        x, y, u = hif.state(t)
        waveform.append(
            dict(
                hours=t,
                HIF_AU=x,
                PHD_capacity_AU_min=y,
                direct=u,
                filtered=hif.state(t, hypoxia.ONSET_H)[2],
            )
        )
    write(dest / "driver.csv", waveform)
    write_json(
        dest / "settings.json",
        dict(
            role="Development only after seeing the 6 h HK2 and SLC2A1 peaks in GSE141941. No new independent response.",
            basis="https://doi.org/10.1074/jbc.M113.500405",
            timing="Figure 3A with Figure 4D medians, step effective hydroxylation from 1 to 0.14, no free time shift. "
            "Optional first-order expression filter with the same 0.70 h constant as in the one-hour RNA fit. "
            "Each induced gene still targets GSE186370's 24 h value in the constant-growth approximation.",
            entry=hypoxia.UPPER,
            broad=hypoxia.GLYCOLYSIS,
            meaning="Only members of the named panel with a 24 h fold above one use the transient drive. "
            "Others keep the original step. Entry was selected after seeing the residuals, so compare it to the broader hypothesis. "
            "PHD is an effective enzyme activity in reporter units and the boundary is one-way, with no oxygen cost in the cell budget. "
            "The 1 h readout uses the buffered 20% reference for these diagnostics. Lysate, selected SILAC and Liu share their earlier assumptions.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
