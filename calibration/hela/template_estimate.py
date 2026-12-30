"""Conditional template projection and exposed-data diagnostics.

Build the frozen inputs from the earlier family-held-out transcript forecasts.
No target is fitted here. The scoring studies have already been released.
"""

from collections import Counter
import csv
import json
import hashlib
import math
import re
import sys

import numpy as np
from scipy.stats import spearmanr

from runs.hela.template_estimate import METHODS, estimate_templates, lift_global
from .measures import DATA, FROZEN, OUT, digest, read, write, write_json

DEST = FROZEN / "template_estimate"
OUTPUT = OUT / "template_estimate"
SOURCE = DATA / "template_estimate"


def freeze():
    prior = OUT / "absolute_translation/crossfit_forecasts.csv.gz"
    maintenance = FROZEN / "turnover/maintenance.csv.gz"
    abundance = FROZEN / "abundance/copies.csv.gz"
    settings = FROZEN / "turnover/settings.json"
    proteins = read(maintenance)
    counts = Counter(r["gene"].upper() for r in proteins)
    typical = json.loads(settings.read_text())["prior"]["typical"]
    by_gene = {}
    for r in proteins:
        g = r["gene"].upper()
        if counts[g] != 1 or ";" in g:
            continue
        rate = float(r["intrinsic_h_inv"])
        if g.startswith("MT-"):
            group = "unassigned"
        elif re.fullmatch(r"RP[LS](?:P)?\d+[A-Z]?", g):
            group = "ribosomal_proteins"
        else:
            group = (
                "slow" if rate < 0.75 * typical else "fast" if rate > 1.5 * typical else "typical"
            )
        by_gene[g] = group
    rows = []
    for r in read(prior):
        gene = r["gene_symbol"].upper()
        rows.append(
            dict(
                gene_symbol=gene,
                bulk_group=by_gene.get(gene, "unassigned"),
                fold=r["fold"],
                **{m: r[m] for m in METHODS},
            )
        )
    write(DEST / "features.csv.gz", rows)
    write_json(
        DEST / "settings.json",
        dict(
            input_sha256={
                str(p.relative_to(FROZEN.parent)): digest(p)
                for p in (prior, maintenance, abundance, settings)
            },
            features_sha256=digest(DEST / "features.csv.gz"),
            grouping="Expression cohort rules on unique gene symbols; missing, ambiguous and mitochondrial mappings assigned to effective unassigned pool.",
            provenance="Earlier family-held-out Battich smFISH correction. Study data already exposed; no targets fitted in this module.",
            n=len(rows),
        ),
    )


def program(extended=False):
    from runs.hela.context import Context
    from runs.hela.expression import Program, ExpressionConfig
    from runs.hela import metabolism

    cfg = ExpressionConfig()
    if extended:
        return Program(
            Context(),
            cfg,
            extra=metabolism.EXTENDED,
            active_overrides=metabolism.active_overrides(cfg, extended=True),
        )
    return Program(
        Context(),
        cfg,
        extra=metabolism.EXTRA,
        active_overrides=(("MDH1", max(cfg.active_fraction, metabolism.MDH1_MIN)),),
    )


def metric(p, y, centered=False):
    p, y = np.asarray(p), np.asarray(y)
    if len(p) == 0 or np.any(p <= 0) or np.any(y <= 0):
        return dict(n=len(p), median_abs_log2=None, mean_abs_log2=None, spearman=None)
    e = np.log2(p / y)
    if centered:
        e -= np.median(e)
    rho = (
        float(spearmanr(p, y).statistic)
        if len(p) >= 3 and np.ptp(p) > 0 and np.ptp(y) > 0
        else None
    )
    return dict(
        n=len(p),
        median_abs_log2=float(np.median(np.abs(e))),
        mean_abs_log2=float(np.mean(np.abs(e))),
        spearman=rho,
    )


def snapshot_name(names):
    tag = hashlib.sha256("\n".join(names).encode()).hexdigest()[:8]
    return f"cohort{len(names)}-{tag}"


def score(extended=False):
    config = json.loads((DEST / "settings.json").read_text())
    if digest(DEST / "features.csv.gz") != config["features_sha256"]:
        raise ValueError("Frozen feature checksum mismatch")
    p = program(extended)
    output = OUTPUT / snapshot_name(p.names)
    features = read(DEST / "features.csv.gz")
    fish = {
        r["gene_symbol"]: (float(r["spots_rep1"]) + float(r["spots_rep2"])) / 2
        for r in read(OUT / "absolute_translation/matched.csv.gz")
        if r["status"] == "matched_positive"
    }
    flux = {r["gene"]: r for r in read(FROZEN / "allocation/forecasts.csv.gz")}
    arango = {
        g: float(r["rpf_mean"]) for g, r in flux.items() if r["footprint_status"] == "eligible"
    }
    park = {
        r["gene"]: (float(r["rpf_rep1"]) + float(r["rpf_rep2"])) / 2
        for r in read(OUT / "allocation/transfer_genes.csv.gz")
        if r["status"] == "matched" and float(r["rpf_share"]) > 0
    }
    guo = {
        r["gene"]: float(r["rpf_count"])
        for r in read(OUT / "footprints/guo_genes.csv.gz")
        if r["status"] == "positive"
    }
    studies = dict(arango=arango, park=park, guo=guo)
    models = json.loads((FROZEN / "footprints/settings.json").read_text())["models"]
    model = models["length"]
    summaries, metrics, cohorts = [], [], []
    explicit_index = {g: i for i, g in enumerate(p.genes)}
    scale = p.c.size_scale * p.config.total_mrna / 580000.0
    for scope in ("focused", "global"):
        for method in METHODS:
            for speed in (6.0, 11.0):
                for active in (0.25, 0.5, 0.75, 1.0, None) if extended else (0.25, 0.5, 0.75, 1.0):
                    for projected in (False, True):
                        counts, meta = estimate_templates(
                            p,
                            method=method,
                            scope=scope,
                            speed_aa_s=speed,
                            active_fraction=active,
                            project=projected,
                        )
                        key = dict(
                            scope=scope,
                            method=method,
                            speed_aa_s=speed,
                            active_fraction=active if active is not None else "program",
                            projected=int(projected),
                        )
                        summaries.append(
                            dict(
                                **key,
                                total_templates=float(counts.sum()),
                                required_ribosomes=meta["required_ribosomes"],
                                available_ribosomes=meta["available_ribosomes"],
                                ribosome_budget_feasible=int(meta["ribosome_budget_feasible"]),
                                minimum_total_templates=meta["minimum_total_templates"],
                                prior_violations=len(meta["prior_violations"]),
                                packing_violations=len(meta["packing_violations"]),
                                max_active_packing=meta["max_active_packing"],
                                kl_displacement=meta["kl_displacement"],
                            )
                        )
                        effective_active = (
                            p.active if active is None else np.full(len(p.names), active)
                        )
                        for i, g in enumerate(p.names):
                            occupied = p.budget_h[i] * p.length[i] / (3600 * speed)
                            packing = (
                                occupied
                                * p.config.spacing_aa
                                / (counts[i] * effective_active[i] * p.length[i])
                            )
                            cohorts.append(
                                dict(
                                    **key,
                                    gene=g,
                                    templates=float(counts[i]),
                                    active_packing=float(packing),
                                    minimum_templates=float(
                                        occupied
                                        * p.config.spacing_aa
                                        / (effective_active[i] * p.length[i])
                                    ),
                                )
                            )
                        if scope == "global":
                            estimates = lift_global(p, counts, method)
                        else:
                            estimates = {g: float(counts[i]) for g, i in explicit_index.items()}
                        # Equal gene weight; spots are assay observations, not total cellular copies.
                        for support in (
                            ("all_positive", "explicit_positive")
                            if scope == "global"
                            else ("explicit_positive",)
                        ):
                            genes = sorted(
                                g
                                for g in fish
                                if g in estimates
                                and estimates[g] > 0
                                and (support == "all_positive" or g in explicit_index)
                            )
                            if not genes:
                                continue
                            result = metric([estimates[g] for g in genes], [fish[g] for g in genes])
                            metrics.append(
                                dict(
                                    **key,
                                    study="battich",
                                    support=support,
                                    observation="spots_per_cell",
                                    **result,
                                )
                            )
                        for study, obs in studies.items():
                            genes = sorted(
                                g for g in obs if g in estimates and estimates[g] > 0 and g in flux
                            )
                            if len(genes) < 3:
                                continue
                            y = [obs[g] for g in genes]
                            j = np.array([float(flux[g]["synthesis_chains_h"]) for g in genes])
                            aa = np.array([float(flux[g]["aa"]) for g in genes])
                            m = np.array([estimates[g] for g in genes])
                            reference = j * aa / (3600 * speed)
                            x = np.log(m / j) - model["x_center"]
                            length = reference * np.exp(
                                np.clip(
                                    model["beta"] * x + model["gamma"] * np.log(aa / 300.0),
                                    -100,
                                    100,
                                )
                            )
                            for label, pred in (
                                ("fixed_flux", reference),
                                ("rna_times_length", m * aa),
                                ("frozen_length_observation", length),
                            ):
                                metrics.append(
                                    dict(
                                        **key,
                                        study=study,
                                        support="positive_global"
                                        if scope == "global"
                                        else "positive_explicit",
                                        observation=label,
                                        **metric(pred, y, centered=True),
                                    )
                                )
    write(output / "scenarios.csv", summaries)
    write(output / "cohorts.csv.gz", cohorts)
    write(output / "scores.csv", metrics)
    write_json(
        output / "context.json",
        dict(
            cohort_count=len(p.names),
            cohort_names=list(p.names),
            explicit_count=len(p.genes),
            features_sha256=config["features_sha256"],
            program_reference=dict(
                total_mrna=float(p.templates.sum()),
                spacing_aa=float(p.config.spacing_aa),
                particles=float(p.particles),
                active_fractions=dict(zip(p.names, map(float, p.active), strict=True)),
                synthesis_chains_h=dict(zip(p.names, map(float, p.budget_h), strict=True)),
                length_aa=dict(zip(p.names, map(float, p.length), strict=True)),
            ),
            exposure="Battich, Arango, Park and Guo have already been examined. Scores are exploratory, not fresh validation.",
            fish="Raw arithmetic mean spots from two replicates, positive matched targets; whole-cell stock comparison depends on detection.",
            footprints="Equal-gene positive common support. RPF scores are centered log2 errors, with assay-specific unknown scale. Fixed flux occupancy is unaffected by changed templates at constant speed.",
            projection="Generalized KL minimum at fixed total and per-cohort packing <= 0.99. Individual genes within bulk cohorts are not constrained; global scores lift cohort totals in source prior proportions.",
            scope="Focused replaces explicit templates and rescales other program cohorts. Global aggregates source gene abundance by turnover groups, with missing mappings in unassigned.",
            feasibility="Per-cohort feasibility is conditional on active fraction, spacing and speed. Global available ribosome budget is reported separately; projection cannot repair a shortfall.",
            uncertainty="Forecasts are out-of-fold for Battich, but total normalization and shared cohort projections can couple folds. No new independent target evaluation. No protein flux or energy changes.",
        ),
    )


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        freeze()
    elif sys.argv[1:] in (["score"], ["score", "extended"]):
        score(extended=len(sys.argv) > 2)
    else:
        raise SystemExit(
            "Usage: python -m calibration.hela.template_estimate freeze|score [extended]"
        )
