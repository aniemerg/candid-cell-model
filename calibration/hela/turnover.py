"""Freeze HeLa turnover forecasts and maintenance budgets.

Only the Zecha development table and frozen abundance inputs are read here.
Independent study numbers remain unopened until the forecast is frozen.
"""
import argparse
import json
from collections import Counter, defaultdict
import math

import numpy as np

from runs.hela.turnover import (
    ATP_EQ_PER_RESIDUE, DOUBLING_H, GROWTH_H_INV, fit_prior, replacement,
    shrink_rate, translation,
)
from .measures import DATA, FROZEN, OUT, digest, fold, read, write, write_json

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


def positive(value):
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) and value > 0 else None


def finite(value):
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def release():
    """Score immutable forecasts against the independent published tables.

    The six-plex rate is an apparent label-loss exponent. The reported
    crossing time may additionally depend on its fitted nonzero offset.
    MitoCoP reports growth-corrected half-lives, with infinite values where
    no finite intrinsic half-life was estimated.
    """
    frozen = FROZEN / "turnover"
    settings = json.loads((frozen / "settings.json").read_text())
    if digest(frozen / "rates.csv.gz") != settings["sha256_rates"]:
        raise ValueError("Use the original frozen turnover forecast")
    forecasts = {r["accession"]: r for r in read(frozen / "rates.csv.gz")}
    abundance = read(FROZEN / "abundance/copies.csv.gz")
    mapped = {r["accession"] for r in abundance if int(r["sc03_hits"]) == 1}
    scores, coverage, proteins, diagnostics = [], [], [], {}
    for study, file in (("sixplex", "sixplex_reserved.csv"), ("mito", "mito_reserved.csv")):
        rows = read(DATA / "turnover" / file)
        counts = Counter(r["accession"] for r in rows if r["accession"])
        observed, predicted = [], {m: [] for m in METHODS}
        timing_obs, timing_pred = [], {m: [] for m in METHODS}
        mapped_flags = []
        discrepancies = []
        for r in rows:
            accession = r["accession"]
            if study == "sixplex":
                obs = positive(r["loss_h_inv"])
                reported_half = positive(r["published_half_h"])
                a, b = finite(r["ria0"]), finite(r["ria_inf"])
                b = 0 if b is None else max(0, b)
                if obs and reported_half and a and a / 2 > b and a > b:
                    reconstructed = math.log((a-b)/(a/2-b)) / obs
                    discrepancies.append(abs(reconstructed - reported_half) / reported_half)
                endpoint = "apparent_label_loss_h_inv"
            else:
                reported_half = positive(r["published_half_h"])
                obs = math.log(2) / reported_half if reported_half else None
                endpoint = "intrinsic_degradation_h_inv"
                kd = finite(r["degradation_label_h_inv"])
                ks = finite(r["synthesis_label_h_inv"])
                mu = math.log(2) / 20.09
                if reported_half and kd and ks and kd > mu and ks > mu:
                    reconstructed = (math.log(2)/(kd-mu) + math.log(2)/(ks-mu))/2
                    discrepancies.append(abs(reconstructed-reported_half)/reported_half)
            status = ("unresolved_mapping" if not accession else "duplicate_accession"
                      if counts[accession] > 1 else "no_finite_endpoint" if not obs
                      else "no_frozen_forecast" if accession not in forecasts else "scored")
            base = dict(study=study, accession=accession, status=status, endpoint=endpoint,
                        sc03_mapped=int(accession in mapped), observed_rate_h_inv=obs,
                        published_half_h=reported_half)
            if status == "scored":
                f = forecasts[accession]
                base["development_status"] = f["source_status"]
                observed.append(obs)
                mapped_flags.append(accession in mapped)
                if study == "sixplex":
                    timing_obs.append(reported_half if reported_half else np.nan)
                for method in METHODS:
                    rate = float(f[method + "_h_inv"])
                    if study == "sixplex":
                        t50 = float(f[method + "_apparent_t50_h"])
                        rate = math.log(2) / t50
                        timing_pred[method].append(t50)
                    predicted[method].append(rate)
                    base[method + "_predicted_h_inv"] = rate
                proteins.append(base)
            else:
                base["development_status"] = ""
                for method in METHODS:
                    base[method + "_predicted_h_inv"] = None
                proteins.append(base)
        flags = np.array(mapped_flags, dtype=bool)
        observed = np.array(observed)
        for cohort, mask in (("all", np.ones(len(observed), dtype=bool)), ("SC03", flags)):
            for method in METHODS:
                p = np.asarray(predicted[method])[mask]
                y = observed[mask]
                if len(y):
                    scores.append(dict(study=study, cohort=cohort, method=method,
                                       endpoint=endpoint, **fold(p, y)))
                if study == "sixplex":
                    t = np.asarray(timing_obs)
                    valid = mask & np.isfinite(t)
                    if np.any(valid):
                        scores.append(dict(study=study, cohort=cohort, method=method,
                                           endpoint="half_time_approx_offset_sensitive",
                                           **fold(np.asarray(timing_pred[method])[valid], t[valid])))
        tally = Counter(p["status"] for p in proteins if p["study"] == study)
        for status, n in sorted(tally.items()):
            coverage.append(dict(study=study, status=status, n=n))
        diagnostics[study] = dict(source_rows=len(rows), scored=len(observed),
                                  frozen_measured=sum(p["study"] == study
                                      and p["status"] == "scored"
                                      and p["development_status"] == "measured" for p in proteins),
                                  relative_half_reconstruction_n=len(discrepancies),
                                  median_relative_half_difference=float(np.median(discrepancies))
                                      if discrepancies else None,
                                  p90_relative_half_difference=float(np.quantile(discrepancies, .90))
                                      if discrepancies else None)
    out = OUT / "turnover"
    write(out / "transfer.csv", scores)
    write(out / "transfer_coverage.csv", coverage)
    write(out / "transfer_proteins.csv.gz", proteins)
    write_json(out / "endpoint_diagnostics.json", diagnostics)
    for row in scores:
        if row["method"] == "shrunk":
            print(row["study"], row["cohort"], row["endpoint"], row["n"],
                  f'{row["median_fold"]:.3f}x')
    return scores


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("development", "release"))
    args = parser.parse_args()
    development() if args.phase == "development" else release()
