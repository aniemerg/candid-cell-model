"""Serial time courses, interventions and numerical sensitivity for one host."""

import csv
from dataclasses import asdict, replace

import numpy as np

from runs.hela.cell import Condition
from runs.hela_gem.adapter import Adapter, shared_cell
from runs.hela_gem.culture import Culture, advance
from runs.hela_gem.material import medium
from runs.hela_gem.network import STORES, J
from runs.hela_gem.observe import measure
from runs.hela_gem.report import (
    coarse,
    matched,
    record,
    stitched,
    summarize,
    write_csv,
    write_json,
)
from runs.hela_gem.units import DATA

from .response_fluxes import ResponseFluxes

COLUMNS = (
    "time_h",
    "cells",
    "growth_h",
    "protein_pg",
    "translation_aa_s",
    "sterol_mM",
    "sterol_pmol",
    "albumin_entry_pmol",
    "albumin_digested_pmol",
    "lysosomal_albumin_fmol",
    "albumin_leucine_pmol",
    "autophagy_signal",
    "induced_protein_pg_h",
    "induced_residues_pmol",
    "induced_leucine_pmol",
    "atp_induced_pmol",
    "riboflavin_mM",
    "riboflavin_pmol",
    "nicotinamide_pmol",
    "inositol_pmol",
    "whole_network_ATP_pmol",
    "whole_network_O2_pmol",
    "full_asparagine_net_pmol",
    "full_glutamine_net_pmol",
    "full_glutamate_net_pmol",
    "requested_aa_s",
    "charged_cyt_pmol",
    "charged_L_fmol_h",
    "mitochondrial_incorporation_pmol",
    "pre_gem_aa_s",
    "gem_factor",
    "synthesis_pg_h",
    "degradation_pg_h",
    "leucine_mM",
    "leucine_free_fmol",
    "leucine_in_fmol_h",
    "glucose_mM",
    "glutamine_mM",
    "medium_lactate_mM",
    "cyt_atp_fmol",
    "energy_charge",
    "incorporated_pmol",
    "recycled_pmol",
    "leucine_in_pmol",
    "glucose_net_pmol",
    "glutamine_in_pmol",
    "lactate_out_pmol",
    "oxygen_pmol",
    "atp_made_pmol",
    "atp_protein_pmol",
    "atp_paths_pmol",
    "atp_processing_pmol",
    "ups_committed_pmol",
    "ups_cleared_pmol",
    "ups_pending_fmol",
    "ups_active_ends",
    "ups_occupied_ends",
    "ASCT2_exchange_pmol",
    "ASCT2_net_gln_pmol",
    "ASCT2_factor",
    "liberated_pmol",
    "nnt_pmol",
    "foregone_atp_pmol",
    "shuttle_NADH_pmol",
    "shuttle_to_path_pmol",
    "rna_factor",
    "renewal_factor",
    "repair_factor",
    "reused_rna_pmol",
    "rna_pmol",
    *(name + "_fmol" for name in STORES),
    "rna_supplied_pmol",
    "oxidative_R5P_pmol",
    "nonoxidative_R5P_pmol",
    "nucleotide_PRPP_pmol",
    "TKT_turnovers_pmol",
    "dna_supplied_pmol",
    "ammonia_mM",
    "ammonia_made_pmol",
    "ammonia_released_pmol",
    "glutamine_made_pmol",
    "glutamine_made_fmol_h",
    "amide_donated_pmol",
    "GSH_made_pmol",
    "GSH_exported_pmol",
    "GSH_synthesis_fmol_h",
    "GSH_medium_mM",
    "FA_made_pmol",
    "FA_imported_pmol",
    "FA_NADPH_pmol",
    "FA_ATP_pmol",
    "net_NADPH_c_pmol",
    "pyruvate_to_FA_pmol",
    "lipogenic_O2_pmol",
    "dna_pmol",
    "pc_pmol",
    "pc_free_and_membrane_fmol",
    "other_rna_fmol",
    "active_constraints",
    "requested_limits",
    "reserve_O2_fmol",
)


def series(a, parts, name):
    """A compact sample of the same joint trajectory, including numerical budgets."""
    rows = []
    for sample in stitched(parts):
        z, check, _ = measure(a, sample)
        p = sample.state[a.y.paths]
        r = {"case": name, **{k: z[k] for k in COLUMNS}}
        r.update(
            glutamine_for_LAT_pmol=a.solver.readouts["Gln_for_exchange"] @ p,
            LAT1_leucine_pmol=p[J["LAT_L"]],
            LAT3_leucine_pmol=p[J["LAT3_L"]],
            SNAT_methionine_pmol=p[J["SNAT_M"]],
            new_serine_pmol=p[J["PHGDH_S"]],
            serine_to_purines_pmol=p[J["serine_C1"]],
            formate_to_purines_pmol=p[J["formate_C1"]],
        )
        for k in (
            "residue_error_pmol",
            "ribose_error_pmol",
            "ribose_carbon_error_pmol",
            "carbon_error_pmol",
            "charge_error_pmol",
            "pending_error_pmol",
            "lysosomal_albumin_error_pmol",
            "precursor_error_pmol",
            "min_precursor_fmol",
            "min_medium_mM",
            "min_free_aa_fmol",
            "min_metabolite_fmol",
            "min_energy_fmol",
            "min_flux_margin_fmol_h",
        ):
            r[k] = check[k]
        rows.append(r)
    return rows


def projection(out, *, policy, interval, rtol, report):
    """Keep the same HeLa extensions and recipe with the full allocation off."""
    return matched(
        out / "projection",
        policy=replace(policy, genome=False),
        interval=interval,
        rtol=rtol,
        report=report,
    )


def uninterrupted(out, *, policy, interval, rtol, report):
    """The original unopened 24 h batch, distinct from the fed switches."""
    report("Uninterrupted 24 h batch and restart from hour 12")
    a = Adapter(shared_cell(), policy)
    c = Culture.start(a)
    control = coarse(a.cell, c.condition, [24.0], rtol=rtol)
    opts = dict(interval=interval, rtol=rtol)
    seg = advance(a, c, 24.0, **opts)
    directory = out / "batch"
    record(
        directory, a, {"batch": [seg]}, controls=control, parameters={"protocol": "batch", **opts}
    )
    # Save the live state, retain the existing bath and every extensive offset.
    # The default 12 h is an actual route-update boundary in this calculation.
    mid = seg.checkpoint(a, c, 12.0)
    mid.save(directory / "hour12.json", a)
    reloaded, restored = Culture.load(directory / "hour12.json")
    suffix = advance(reloaded, restored, 24.0, **opts)
    state_scale = np.maximum(1.0, abs(seg.end.state))
    delta = np.max(abs(seg.end.state - suffix.end.state) / state_scale)
    with (DATA / "reference/trajectory.csv").open() as f:
        original = list(csv.DictReader(f))
    metrics = (
        "cells",
        "translation_aa_s",
        "glucose_mM",
        "glutamine_mM",
        "medium_lactate_mM",
        "energy_charge",
        "protein_pg",
        "growth_h",
    )
    differences = {
        k: max(abs(float(y[k]) - x[k]) for x, y in zip(control, original, strict=True))
        for k in metrics
    }
    info = dict(
        host_vs_pre_adapter_max_abs=differences,
        restart_h=12.0,
        renewed=False,
        states=len(seg.end.state),
        max_scaled_state_delta=delta,
        same_genome_throughput=seg.end.history.keys() == suffix.end.history.keys()
        and all(np.array_equal(seg.end.history[k], suffix.end.history[k]) for k in seg.end.history),
        same_genome_products=seg.end.products == suffix.end.products,
        scale="max(1, absolute uninterrupted final value) for each state",
        restart_on_planning_boundary=any(s.time_h == 12.0 for s in seg.windows),
        at_24h=summarize([measure(a, suffix.samples[-1])[0]]),
    )
    write_json(directory / "comparison.json", info)
    return info


def sensitivity(out, *, policy, interval, rtol, report):
    """Switch L at 8 and 16 h. All policy choices apply from hour zero."""
    settings = [
        ("base", policy, interval, rtol),
        ("half_interval", policy, interval / 2, rtol),
        ("quarter_interval", policy, interval / 4, rtol),
        ("tighter_solver", policy, interval, rtol / 10),
        ("spare_gln", replace(policy, selection="spare_gln"), interval, rtol),
        ("fixed_carriers", replace(policy, parallel_carriers=False), interval, rtol),
        (
            "alternative_LAT_donors",
            replace(policy, selection="spare_gln", additional_donors=True),
            interval,
            rtol,
        ),
        ("low_soluble_precursors", replace(policy, reserve_scale=0.25), interval, rtol),
        ("no_obligate_FA_synthesis", replace(policy, lipogenesis=0.0), interval, rtol),
        ("local_expansion_FA", replace(policy, lipogenesis=1.0), interval, rtol),
        ("PC_from_protein", replace(policy, pc_source="protein"), interval, rtol),
        ("PC_from_area", replace(policy, pc_source="geometry"), interval, rtol),
        ("optical_glutathione", replace(policy, gsh_fmol=4.6 * 2.425), interval, rtol),
        ("half_LARS1", replace(policy, lars_activity=0.5), interval, rtol),
        ("slow_LARS1_assay", replace(policy, lars_assay="slow"), interval, rtol),
        ("no_GSH_export", replace(policy, gsh_efflux_h=0.0), interval, rtol),
        ("no_ASCT2", replace(policy, asct_activity=0.0), interval, rtol),
        ("limited_ASCT2", replace(policy, asct_activity=0.2), interval, rtol),
        ("lower_UPS_share", replace(policy, proteasome_fraction=0.5), interval, rtol),
        ("no_induced_clearance", replace(policy, induced_loss_h=0.0), interval, rtol),
        ("broad_starvation_rate", replace(policy, induced_loss_h=0.009), interval, rtol),
        ("half_proteasome", replace(policy, proteasome_activity=0.5), interval, rtol),
        ("no_UPS", replace(policy, proteasome_activity=0.0), interval, rtol),
        ("low_UBA1", replace(policy, uba1_activity=0.01), interval, rtol),
        ("no_recycling", replace(policy, recycling=0.0), interval, rtol),
        ("recycling_40pct", replace(policy, recycling=0.4), interval, rtol),
        ("full_recycling", replace(policy, recycling=1.0), interval, rtol),
        ("high_glucose_S3_pools", replace(policy, pool_source="s3"), interval, rtol),
        ("no_RNA_reuse", replace(policy, rna_recycling=0.0), interval, rtol),
        ("open_formate", replace(policy, formate_share=1.0), interval, rtol),
        ("oxidative_ribose", replace(policy, nonoxidative_share=0.0), interval, rtol),
        ("more_nonoxidative_ribose", replace(policy, nonoxidative_share=0.8), interval, rtol),
    ]
    cases, summaries, histories = {}, [], []
    for label, p, step, tolerance in settings:
        report(f"Withdrawal and refeeding, {label}")
        a = Adapter(shared_cell(), p)
        c = Culture.start(a)
        parts = []
        for stop, bath in ((8.0, None), (16.0, medium(L=0.0)), (24.0, medium())):
            start = c if bath is None else c.renew(a, bath)
            parts.append(
                advance(
                    a, start, stop, interval=step, rtol=tolerance, include=(stop - 7.75, stop - 7.5)
                )
            )
            c = parts[-1].end
        rows = series(a, parts, label)
        histories.extend(rows)
        cases[label] = dict(interval_h=step, rtol=tolerance, policy=asdict(p))
        if label == "base":
            reference = rows
        end = rows[-1]
        comparison = dict(
            case=label, interval_h=step, rtol=tolerance, windows=sum(len(p.windows) for p in parts)
        )
        for t in (8.0, 8.25, 9.0, 12.0, 16.0, 16.25, 17.0, 24.0):
            r = next(x for x in rows if x["time_h"] == t)
            comparison[f"aa_s_{t:g}h"] = r["translation_aa_s"]
        for k in (
            "cells",
            "translation_aa_s",
            "incorporated_pmol",
            "glutamine_in_pmol",
            "leucine_in_pmol",
            "glucose_net_pmol",
            "lactate_out_pmol",
            "atp_paths_pmol",
            "glutamine_for_LAT_pmol",
            "SNAT_methionine_pmol",
            "reused_rna_pmol",
        ):
            comparison[k] = end[k]
            comparison[k + "_delta"] = end[k] - reference[-1][k]
        for k in ("translation_aa_s", "cells", "leucine_in_pmol", "incorporated_pmol"):
            comparison["max_abs_delta_" + k] = max(
                abs(z[k] - ref[k]) for z, ref in zip(rows, reference, strict=True)
            )
        summaries.append(comparison)
        write_json(out / "sensitivity_settings.json", cases)
        write_csv(out / "sensitivity.csv", summaries)
        write_csv(out / "sensitivity_timeseries.csv", histories)


def challenges(out, *, policy, interval, rtol, report):
    """Intervene at 8 h on the same fed cell, then restore the reference at 16 h.

    Interventions do not change how previous extensive totals are interpreted.
    In particular, do not switch recovery coefficients inside these segments.
    """
    a = Adapter(shared_cell(), policy)
    c = Culture.start(a)
    start = advance(a, c, 8.0, interval=interval, rtol=rtol).end
    cases = (
        ("fed", {}, {}, {}),
        ("no_leucine", {}, dict(L=0.0), {}),
        ("no_leucine_ATG7_off", dict(atg7_activity=0.0), dict(L=0.0), {}),
        ("no_glutamine", {}, {}, dict(glutamine_mM=0.0)),
        ("no_glutamine_no_GLUL", dict(glul_activity=0.0), {}, dict(glutamine_mM=0.0)),
        ("low_oxygen", {}, {}, dict(oxygen_mM=0.01)),
        ("no_glucose", {}, {}, dict(glucose_mM=0.0)),
        ("no_choline", {}, dict(Cho=0.0), {}),
        ("no_serine_or_glycine", {}, dict(S=0.0, G=0.0), {}),
        ("no_leucine_no_UPS", dict(proteasome_activity=0.0), dict(L=0.0), {}),
        ("half_LARS1", dict(lars_activity=0.5), {}, {}),
        ("LAT1_off", dict(lat_activity=0.0), {}, {}),
        ("NNT_off", dict(nnt_activity=0.0), {}, {}),
        ("NNT_off_proline", dict(nnt_activity=0.0), dict(P=0.3), {}),
        ("low_RPIA", dict(nucleotide_activity=0.2), {}, {}),
        ("TKT_off", dict(tkt_activity=0.0), {}, {}),
        ("no_cystine", {}, dict(CySS=0.0), {}),
        ("no_CySS_with_Cys", {}, dict(CySS=0.0, C=0.4), {}),
        ("GCL_off", dict(gcl_activity=0.0), {}, {}),
        ("no_exogenous_FA", {}, dict(FA=0.0), {}),
        ("low_FASN", dict(fasn_activity=0.1), {}, {}),
        ("low_FASN_import", dict(fasn_activity=0.1, lipogenesis=0.0), {}, {}),
        ("low_choline_kinase", dict(membrane_activity=0.2), {}, {}),
        ("assay_low", dict(kinetics="assay_low"), {}, {}),
        ("assay_high", dict(kinetics="assay_high"), {}, {}),
        ("no_accessible_sterol", {}, dict(sterol=0.0), {}),
        ("NPC1L1_off", dict(enzyme_fractions="NPC1L1=0"), {}, {}),
        ("no_riboflavin", {}, dict(riboflavin=0.0), {}),
        ("no_inositol", {}, dict(inositol=0.0), {}),
        ("UAP1_off", dict(enzyme_fractions="UAP1=0"), {}, {}),
        ("lower_ALG11", dict(enzyme_fractions="ALG11=0.5"), {}, {}),
        ("DPM2_off", dict(enzyme_fractions="DPM2=0"), {}, {}),
    )
    inputs = {}
    records = []
    fluxes = ResponseFluxes()
    for name, changes, recipe, fuel in cases:
        report(f"Intervention from the same 8 h state, {name}")
        target = Adapter(a.cell, replace(policy, **changes))
        treated = start.renew(target, medium(**recipe), replace(c.condition, **fuel))
        period = advance(target, treated, 16.0, interval=interval, rtol=rtol, include=(8.25, 8.5))
        restored = period.end.renew(a, medium(), c.condition)
        recovery = advance(a, restored, 24.0, interval=interval, rtol=rtol, include=(16.25, 16.5))
        # Keep both sides of medium changes: identical stocks, different rates.
        records.extend(dict(period="challenge", **r) for r in series(target, [period], name))
        records.extend(dict(period="recovery", **r) for r in series(a, [recovery], name))
        fluxes.capture(target, name, "challenge", period)
        fluxes.capture(a, name, "recovery", recovery)
        inputs[name] = dict(policy_delta=changes, medium_override_mM=recipe, host_delta=fuel)
        write_csv(out / "interventions.csv", records)
    fluxes.save(out)
    write_json(
        out / "interventions.json",
        dict(
            initial=asdict(policy),
            medium="dmem",
            condition=asdict(c.condition),
            exposure_h=[8.0, 16.0],
            restoration_h=[16.0, 24.0],
            changes=inputs,
            interval_h=interval,
            rtol=rtol,
        ),
    )
    write_csv(out / "interventions.csv", records)


def depletion(out, *, policy, interval, rtol, report):
    """A finite well which loses leucine through use, without an imposed zero."""
    report("Finite bath at higher density, 20 and 800 µM L, feed both after 12 h")
    a = Adapter(shared_cell(50000.0, 0.05), policy)
    cond = Condition(glucose_mM=25.0, glutamine_mM=4.0)
    opts = dict(interval=interval, rtol=rtol, sample_h=0.5)
    histories = []
    for name, dose in (("ample", 0.8), ("limited", 0.020)):
        start = Culture.start(a, condition=cond, bath=medium(L=dose))
        seg = advance(a, start, 12.0, **opts)
        end = advance(a, seg.end.renew(a, medium()), 20.0, **opts)
        histories.extend(dict(period="initial", **r) for r in series(a, [seg], name))
        histories.extend(dict(period="replenished", **r) for r in series(a, [end], name))
    write_csv(out / "finite_bath.csv", histories)
    write_csv(
        out / "finite_bath_coarse.csv", coarse(a.cell, cond, [12.0, 20.0], sample_h=0.5, rtol=rtol)
    )
    write_json(
        out / "finite_bath.json",
        dict(
            well=asdict(a.cell.well),
            medium="dmem",
            policy=asdict(policy),
            condition=asdict(cond),
            limited_mM=0.020,
            ample_mM=0.8,
            renewal_mM=0.8,
            renewal_h=12.0,
            stop_h=20.0,
            **opts,
        ),
    )


def membranes(out, *, policy, interval, rtol, report):
    """Donor storage versus membrane demand, without changing all other pools.

    Remove extracellular choline after 8 h, leave it out for 16 h. Restore
    it for 8 h. Each alternative starts from its own matched PC estimate.
    The control for the turnover sensitivity shares the same initial pool.
    """
    opts = dict(interval=interval, rtol=rtol, sample_h=0.5)
    rows, settings = [], {}
    for name, pc, turnover, cho in [
        ("fed", "cell", policy.pc_loss_h, 0.0286),
        ("no_choline", "cell", policy.pc_loss_h, 0.0),
        ("protein_transfer", "protein", policy.pc_loss_h, 0.0),
        ("geometry_transfer", "geometry", policy.pc_loss_h, 0.0),
        ("no_net_repair", "cell", 0.0, 0.0),
        ("faster_net_repair", "cell", 0.02, 0.0),
    ]:
        report(f"16 h membrane supply challenge, {name}")
        p = replace(policy, pc_source=pc, pc_loss_h=turnover)
        a = Adapter(shared_cell(), p)
        start = advance(a, Culture.start(a), 8.0, **opts).end
        period = advance(a, start.renew(a, medium(Cho=cho)), 24.0, **opts)
        restored = advance(a, period.end.renew(a, medium()), 32.0, **opts)
        for label, segment in [("challenge", period), ("restored", restored)]:
            for row in series(a, [segment], name):
                rows.append(dict(period=label, **row))
        settings[name] = dict(
            challenge_choline_mM=cho, pc_target_fmol=a.structure.pc, policy=asdict(p)
        )
    write_csv(out / "membranes.csv", rows)
    write_json(
        out / "membranes.json",
        dict(
            recipe="dmem",
            challenge_h=[8, 24],
            recovery_h=[24, 32],
            cases=settings,
            note="Net PC loss is assumed. Neither the label half-time nor all lipids are a PC sink.",
            **opts,
        ),
    )
