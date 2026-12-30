"""Freeze HeLa turnover forecasts and maintenance budgets.

Only the Zecha development table and frozen abundance inputs are read here.
Independent study numbers remain unopened until the forecast is frozen.
"""
import argparse
from collections import defaultdict
import math

import numpy as np

from runs.hela.turnover import (
    ATP_EQ_PER_RESIDUE, DOUBLING_H, GROWTH_H_INV, fit_prior, replacement,
    shrink_rate, translation,
)
from .measures import DATA, FROZEN, OUT, digest, read, write, write_json

DA_PER_PG = 6.02214076e11
METHODS = ("typical", "raw", "shrunk")
SOURCE = DATA / "turnover/zecha_hela_turnover.csv"


def indexed_source(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["uniprot_accession"]].append(row)
    return grouped


def eligible_rate(group):
    if len(group) != 1 or group[0]["multiple_base_accessions"] != "false":
        return None
    value = group[0]["intrinsic_degradation_h_inv"]
    return float(value) if value and float(value) > 0 else None


def budget(copies, mass, aa, rate, growth, extra_pg=0, extra_rate=0):
    """Whole-cell budget, adding any unassigned mass with an assumed 110 Da/residue."""
    loss, dilution, synth = replacement(copies, rate, growth)
    extra_chains_mass_loss = extra_pg * extra_rate
    extra_chains_mass_dilution = extra_pg * growth
    loss_pg = float(np.dot(loss, mass) / DA_PER_PG) + extra_chains_mass_loss
    dilution_pg = float(np.dot(dilution, mass) / DA_PER_PG) + extra_chains_mass_dilution
    extra_aa = extra_pg * DA_PER_PG / 110
    intrinsic_residues_h = float(np.dot(loss, aa)) + extra_aa * extra_rate
    growth_residues_h = float(np.dot(dilution, aa)) + extra_aa * growth
    return dict(protein_pg=float(np.dot(copies, mass) / DA_PER_PG) + extra_pg,
                intrinsic_loss_pg_h=loss_pg, growth_replacement_pg_h=dilution_pg,
                synthesis_pg_h=loss_pg + dilution_pg,
                intrinsic_translation_atp_eq_s=intrinsic_residues_h * ATP_EQ_PER_RESIDUE / 3600,
                growth_translation_atp_eq_s=growth_residues_h * ATP_EQ_PER_RESIDUE / 3600,
                total_translation_atp_eq_s=(intrinsic_residues_h + growth_residues_h)
                * ATP_EQ_PER_RESIDUE / 3600)


def development():
    source = read(SOURCE)
    groups = indexed_source(source)
    prior = fit_prior(source)
    abundance_path = FROZEN / "abundance/copies.csv.gz"
    abundance = {r["accession"]: r for r in read(abundance_path)}
    accessions = sorted(set(groups) | set(abundance))
    records = []
    for accession in accessions:
        group = groups.get(accession, [])
        raw = eligible_rate(group)
        status = ("measured" if raw is not None else "no_finite_rate" if len(group) == 1
                  and group[0]["multiple_base_accessions"] == "false"
                  else "ambiguous" if group else "absent")
        values = dict(typical=prior["typical"], raw=raw if raw is not None else prior["typical"],
                      shrunk=shrink_rate(raw, prior))
        record = dict(accession=accession, gene=abundance.get(accession, {}).get("gene", "")
                      or (group[0]["source_gene_symbol"] if group else ""),
                      source_status=status, raw_observed_h_inv=raw)
        for method, rate in values.items():
            record[method + "_h_inv"] = rate
            # Comparable 50% label replacement requires a growth assumption.
            record[method + "_apparent_t50_h"] = math.log(2) / (rate + GROWTH_H_INV)
        records.append(record)
    dest = FROZEN / "turnover"
    out = OUT / "turnover"
    write(dest / "rates.csv.gz", records)

    chain = {r["accession"]: r for r in records}
    proteins = list(abundance.values())
    copies = np.array([float(r["input_copies"]) for r in proteins])
    mass = np.array([float(r["mass_Da"]) for r in proteins])
    aa = np.array([float(r["aa"]) for r in proteins])
    mapped = np.array([int(r["sc03_hits"]) == 1 for r in proteins])
    known = np.array([chain[r["accession"]]["source_status"] == "measured" for r in proteins])
    per_chain = []
    for i, r in enumerate(proteins):
        rate = chain[r["accession"]]["shrunk_h_inv"]
        loss, dilution, synth = replacement(copies[i], rate)
        per_chain.append(dict(accession=r["accession"], gene=r["gene"],
                              source_status=chain[r["accession"]]["source_status"],
                              sc03_mapped=int(mapped[i]), input_copies=copies[i],
                              intrinsic_h_inv=rate, intrinsic_loss_chains_h=float(loss),
                              growth_replacement_chains_h=float(dilution),
                              synthesis_chains_h=float(synth),
                              translation_atp_eq_s=float(translation(copies[i], rate, aa[i]))))
    write(dest / "maintenance.csv.gz", per_chain)
    budgets = []
    for method in METHODS:
        rates = np.array([chain[r["accession"]][method + "_h_inv"] for r in proteins])
        for doubling in (17.5, DOUBLING_H, 32.3):
            growth = math.log(2) / doubling
            for unknown in ("low", "central", "high"):
                fill = {"low": prior["low_sensitivity"], "central": prior["typical"],
                        "high": prior["high_sensitivity"]}[unknown]
                # Missing chain-specific measurements vary together with unassigned mass.
                # This is a sensitivity scenario, not a fitted confidence interval.
                scenario_rate = np.where(known, rates, fill)
                budgets.append(dict(method=method, doubling_h=doubling,
                                    growth_h_inv=growth, unknown_rate_scenario=unknown,
                                    **budget(copies, mass, aa, scenario_rate, growth,
                                             extra_pg=25, extra_rate=fill)))
    write(out / "budgets.csv", budgets)
    coverage = dict(chains=len(proteins), measured_chains=int(known.sum()),
                    measured_mass_pg=float(np.dot(copies[known], mass[known]) / DA_PER_PG),
                    assigned_mass_pg=float(np.dot(copies, mass) / DA_PER_PG),
                    sc03_mapped_mass_pg=float(np.dot(copies[mapped], mass[mapped]) / DA_PER_PG),
                    measured_sc03_chains=int((known & mapped).sum()))
    # Distortion relative to the source, without claiming independent accuracy.
    raw = np.array([float(r["intrinsic_degradation_h_inv"]) for r in source
                    if r["intrinsic_degradation_h_inv"]])
    distortion = []
    for method in METHODS:
        pred = np.array([r[method + "_h_inv"] for r in records if r["source_status"] == "measured"])
        truth = np.array([r["raw_observed_h_inv"] for r in records if r["source_status"] == "measured"])
        error = np.abs(np.log2(pred / truth))
        distortion.append(dict(method=method, n=len(error), median_abs_log2=float(np.median(error)),
                               p90_abs_log2=float(np.quantile(error, .90))))
    write(out / "source_distortion.csv", distortion)
    settings = dict(prior=prior, growth_h_inv=GROWTH_H_INV, doubling_h=DOUBLING_H,
                    growth_source="Boisvert 2012 measured 24.67 h, borrowed across HeLa studies",
                    sixplex_comparison="Forecast T50 = ln(2)/(intrinsic + growth); growth borrowed",
                    mito_comparison="Intrinsic rates; MitoCoP mitochondrial fraction, 20.09 h doubling",
                    shrinkage="50% log blend with median after 2.5/97.5 percentiles, assumed",
                    unknown="Median fallback. Sensitivity replaces unknown rates with 10th/90th percentiles",
                    translation="4 ATP equivalents per residue, approximate; excludes other costs",
                    unassigned="25 pg assumed, 110 Da per residue; 250 pg total",
                    coverage=coverage, sha256_source=digest(SOURCE),
                    sha256_abundance=digest(abundance_path), sha256_rates=digest(dest / "rates.csv.gz"),
                    sha256_maintenance=digest(dest / "maintenance.csv.gz"))
    write_json(dest / "settings.json", settings)
    print("Frozen turnover forecast", len(records), "accessions;", coverage)
    return settings


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("development",))
    parser.parse_args()
    development()
