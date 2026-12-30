"""Freeze RNA-driven predictions for early RNA and later protein effects.

The Liu exchange failure is known. Revisit these same fluxes in development.
No protein or 1 h RNA outcomes set the transcription factors applied here.
"""

from dataclasses import replace
from pathlib import Path
import sys

from runs.hela import hypoxia
from runs.hela.cell import Cell
from . import exchange, exchange_release
from .measures import FROZEN, write, write_json, digest, DATA

LOCK = FROZEN / "hypoxia"
PRIMARY = "full"
SETTINGS = (
    "control",
    "full",
    "half",
    "glycolysis",
    "minimum",
    "maximum",
    "direct",
    "single_transport",
    "single_HK",
    "adaptive",
    "slower",
)
SCHEDULE = (0, 1, 4, 8, 12, 16, 24, 36, 48, 60, 72)


def configure(protocol, tag, o2):
    cfg, u = exchange.configuration(tag if tag in ("adaptive", "slower") else "assay", o2)
    if protocol == "GEO":
        cfg = replace(
            cfg,
            finite_glucose=False,
            finite_organic_acids=False,
            fuel=replace(cfg.fuel, finite=False),
        )
        u = replace(u, glucose_mM=25.0, pyruvate_mM=0.0, glutamine_mM=2.0)
    if protocol == "SILAC":
        cfg = replace(cfg, well=replace(cfg.well, medium_ml=15.0, initial_cells=5.0e5))
        u = replace(u, glucose_mM=25.0, pyruvate_mM=0.0, glutamine_mM=4.0)
    return cfg, u


def program(cell, tag, u):
    if tag == "control":
        return u
    subset = {
        "glycolysis": hypoxia.GLYCOLYSIS,
        "single_HK": ("HK1", "HK2"),
        "single_transport": ("SLC2A1",),
    }
    return hypoxia.response(
        cell,
        u,
        targets=subset.get(tag),
        key=tag if tag in ("minimum", "maximum") else "fold",
        power=0.5 if tag == "half" else 1.0,
        invert=tag != "direct",
    )


def simulate(protocol, tag, o2, *, rtol=2e-7):
    cfg, u = configure(protocol, tag, o2)
    c = Cell(cfg)
    if o2 == 1:
        u = program(c, tag, u)
    tr = c.integrate(SCHEDULE if protocol == "SILAC" else SCHEDULE[:7], u, rtol=rtol)
    rows = tr.rows()
    exchanges = []
    if protocol == "Liu":
        n = cfg.well.initial_cells
        a, b = rows[0], rows[-1]
        exchanges = exchange.interval(tag, o2, a, b, n)
        for t in (48, 72):
            tr = tr.continue_with([t - 12, t], renew_carbon=True, rtol=rtol)
            rows.extend(tr.rows())
            z = rows[-1]
            exchanges.extend(exchange.interval(tag, o2, b, z, n))
            b = z
        exchanges.extend(exchange.interval(tag, o2, a, b, n))
    return rows, exchanges


def matched(protocol, tag, base, hyp):
    data, system = [], []
    genes = tuple(hypoxia.panel())
    for b, h in zip(base, hyp, strict=True):
        if h["time_h"] != b["time_h"]:
            raise ValueError("Sampling grid mismatch")
        common = dict(protocol=protocol, scenario=tag, time_h=h["time_h"])
        for gene in genes:
            z = dict(**common, gene=gene, input_RNA_24h=hypoxia.panel()[gene]["fold"])
            for k in ("mrna", "mrna_synthesis_h", "ribosomes", "chains", "chains_h"):
                key = gene + "_" + k
                z[k + "_ratio"] = h[key] / b[key] if b[key] else None
            z["per_mass"] = z["chains_ratio"] * b["protein_pg"] / h["protein_pg"]
            z["base_chains"] = b[gene + "_chains"]
            z["low_chains"] = h[gene + "_chains"]
            data.append(z)
        for arm, r in (("ambient", b), ("hypoxia", h)):
            fields = (
                "cells",
                "translation_aa_s",
                "mRNA_copies",
                "ribosomes",
                "free_ribosomes",
                "protein_pg",
                "energy_charge",
                "glucose_mM",
                "glutamine_mM",
                "medium_lactate_mM",
                "growth_h",
                "glucose_in_fmol_h",
                "lactate_out_fmol_h",
                "oxygen_fmol_h",
                "energy_error_fmol",
                "carbon_error_pmol",
                "gln_carbon_error_pmol",
                "nitrogen_error_pmol",
                "min_energy_fmol",
                "min_metabolites_fmol",
            )
            system.append(
                dict(
                    **common,
                    arm=arm,
                    ATP_fmol=r["cyt_atp_fmol"] + r["matrix_atp_fmol"],
                    **{k: r[k] for k in fields},
                )
            )
    return data, system


def forecast(folder=LOCK):
    all_genes, system, flux = [], [], []
    for protocol in ("Liu", "GEO", "SILAC"):
        control = {}
        for tag in SETTINGS:
            el = tag if tag in ("adaptive", "slower") else "assay"
            if el not in control:
                control[el] = simulate(protocol, el, 19 if protocol == "SILAC" else 21)
            b, ref = control[el]
            h, x = simulate(protocol, tag, 1)
            flux.extend(dict(r, scenario=tag) for r in ref)
            flux.extend(x)
            data, g = matched(protocol, tag, b, h)
            all_genes.extend(data)
            system.extend(g)
            print(
                protocol,
                tag,
                *(round(x[6][k], 4) for k in exchange.KEYS)
                if x
                else [
                    round(r["chains_ratio"], 3)
                    for r in data
                    if r["time_h"] == h[-1]["time_h"] and r["gene"] in ("SLC2A1", "HK2", "LDHA")
                ],
                flush=True,
            )
    write(folder / "predictions.csv.gz", all_genes)
    write(folder / "systems.csv", system)
    write(folder / "intervals.csv", flux)
    exchange_release.save(flux, folder)
    write_json(
        folder / "settings.json",
        dict(
            sources=dict(
                rna="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186370",
                flux="https://doi.org/10.3390/ijms23020989",
                protein="https://doi.org/10.1155/2015/678527",
            ),
            role="Liu 3A/B/D levels known, development only. Use GSE186370 24h/control "
            "empirical transcript ratios to set enzyme supply. No use of the 1 h RNA columns "
            "or SILAC protein values in development or selection. A common raw count file was "
            "available. Methods and sample labels known. Different HeLa preparations.",
            primary="full",
            baseline="control",
            rivals=["no_change", "direct_RNA", "half", "glycolysis"],
            design="GEO control siRNA 21% vs 1% oxygen. Assume buffered 25 mM glucose, 2 mM Gln, "
            "no pyruvate. Compare matched mRNA ratio at 1 h. SILAC HeLa P, heavy hypoxia 1%, "
            "light 19%, 72 h high-glucose DMEM, dialyzed FBS. Assume 25 mM glucose, 4 mM Gln, "
            "no pyruvate, 500000 cells/15 mL, no feed. Ambient O2 nominal 0.2 mM at 21%. "
            "No HIF kinetics, global transcription shift or adaptation of the translation system "
            "beyond its existing regulation. Compare protein by mass, cell ratio secondary.",
            score="For each challenge use mean absolute log2 error and bias among measured matched genes. "
            "Keep secondary glycolytic panel and direction sensitivity. Equal RNA fold at 1h "
            "or protein fold at 72h is a naive alternative. Use one row per gene, unambiguous "
            "positive protein ratios only, no missing-value imputation. Report sample overlap.",
            prediction_sha256=digest(folder / "predictions.csv.gz"),
            inputs_sha256=digest(DATA / "hypoxia" / "rna_24h.csv"),
        ),
    )


if __name__ == "__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv) > 1 else LOCK)
