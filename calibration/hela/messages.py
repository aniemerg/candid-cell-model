"""Generate the reference RNA budget and a sealed-study forecast.

Run PYTHONPATH=src:. python -B -m calibration.hela.messages freeze
No target-study data are read by this command.
"""
import csv
import gzip
import io
import json
import math
from pathlib import Path
import sys

import numpy as np

from runs.hela.expression import Program, ExpressionConfig
from runs.hela.context import Context
from runs.hela import metabolism as met
from runs.hela.messages import MessageProgram
from runs.hela.rna_decay import (
    conditional_intrinsic_loss, MEDIAN_APPARENT_H_INV, EXPLORATORY_WEIGHT,
)
from runs.hela.transcripts import SOURCE_GROWTH_H_INV, _stocks

ROOT = Path(__file__).resolve().parent
FROZEN = ROOT / "frozen/messages"
OUT = ROOT / "outputs/messages"
SOURCE = ROOT / "frozen/rna_decay/forecast.csv.gz"
TIMES = (0, 1, 2, 3, 4, 5, 6)
LN2 = math.log(2)


def write_csv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".gz":
        with path.open("wb") as raw:
            with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as z:
                with io.TextIOWrapper(z, newline="") as f:
                    w = csv.DictWriter(f, fieldnames=fields)
                    w.writeheader()
                    w.writerows(rows)
    else:
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)


def reference():
    config = ExpressionConfig()
    program = Program(Context(), config, extra=met.EXTRA,
                      active_overrides=(("MDH1", max(config.active_fraction, met.MDH1_MIN)),))
    msg = MessageProgram(program)
    loss = msg.loss
    median = max(0, MEDIAN_APPARENT_H_INV - SOURCE_GROWTH_H_INV)
    shrunk = loss.copy()
    for i, gene in enumerate(program.genes):
        candidate = conditional_intrinsic_loss(
            gene, gene_weight=EXPLORATORY_WEIGHT, capped="bound")
        if candidate is not None:
            shrunk[i] = candidate
    return program, msg, median, shrunk


def budget():
    p, m, median, shrunk = reference()
    rows = []
    for policy, loss in (("current", m.loss), ("generic", np.full_like(m.loss, median)),
                         ("shrunk_0.86", shrunk)):
        for growth in (0.0, p.c.growth, LN2 / 20):
            for source_growth in (SOURCE_GROWTH_H_INV,):
                # Compare policies at the same stock and reference growth.
                birth = m.copies * (loss + m.reference_growth)
                deg = m.copies * loss
                dil = m.copies * growth
                rows.append(dict(policy=policy, growth_h_inv=growth,
                    source_growth_h_inv=source_growth, templates=m.copies.sum(),
                    synthesis_copies_h=birth.sum(), degradation_copies_h=deg.sum(),
                    dilution_copies_h=dil.sum(),
                    synthesis_relative_to_generic=birth.sum() /
                    (m.copies * (median + m.reference_growth)).sum(),
                    nt_h_at_2000nt=birth.sum() * 2000,
                    nt_h_at_1500nt=birth.sum() * 1500,
                    nt_h_at_3000nt=birth.sum() * 3000))
    write_csv(OUT / "budget.csv", list(rows[0]), rows)
    rows = []
    for i, gene in enumerate(p.names):
        for policy, loss in (("current", m.loss[i]), ("generic", median),
                             ("shrunk_0.86", shrunk[i])):
            k = loss + m.reference_growth
            for hours in (6, 24):
                for factor in (0.0, 0.5):
                    # Step changes transcription only, at fixed reference growth.
                    end = factor + (1-factor) * math.exp(-k * hours)
                    rows.append(dict(gene=gene, policy=policy,
                        reference_copies=m.copies[i], active_copies=m.copies[i]*m.active_fraction[i],
                        intrinsic_h_inv=loss, apparent_h_inv=k,
                        basal_synthesis_copies_h=m.copies[i]*k,
                        transcription_factor=factor, hours=hours,
                        normalized_templates=end,
                        normalized_active_copies=m.copies[i]*m.active_fraction[i]*end))
    write_csv(OUT / "cohort_steps.csv", list(rows[0]), rows)


def freeze():
    stocks = _stocks()
    with gzip.open(SOURCE, "rt", newline="") as f:
        source = list(csv.DictReader(f))
    rows = []
    for r in source:
        gene = r["gene_symbol"]
        if gene not in stocks or r["capped"] != "0":
            continue
        k = float(r["predicted_apparent_h_inv"])
        if not math.isfinite(k) or k <= 0:
            continue
        median = float(r["median_apparent_h_inv"])
        rows.append(dict(gene_symbol=gene, source_apparent_h_inv=k,
            source_intrinsic_h_inv=max(0., k-SOURCE_GROWTH_H_INV),
            baseline_apparent_h_inv=median,
            **{f"log2_relative_{t}h": -(k-median)*t/LN2 for t in TIMES}))
    write_csv(FROZEN / "wu_forecast.csv.gz", list(rows[0]), rows)
    (FROZEN / "settings.json").write_text(json.dumps(dict(
        target="Wu et al. GSE126520 HeLa actinomycin D, 0–6 h",
        eligible="Unique positive uncapped Arango WT symbol intersecting positive Nagaraj stocks",
        n=len(rows), times_h=TIMES,
        prediction="log2 fold change relative to a median-rate transcript, -(k_i-k_median)*t/ln(2)",
        baseline="Median-rate transcript, zero relative log2 fold change",
        source_growth_h_inv=SOURCE_GROWTH_H_INV,
        primary="Within-time median-centered log2 fold change on matched genes; no absolute RNA inference",
        exclusions="Missing or nonpositive target values; nonunique IDs; no target data inspected"
    ), indent=2) + "\n")
    budget()


if __name__ == "__main__":
    if sys.argv[1:] != ["freeze"]:
        raise SystemExit("Usage: python -m calibration.hela.messages freeze")
    freeze()
