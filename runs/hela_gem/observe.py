"""Report realized fluxes and independent, living-population balance identities."""

import numpy as np

from runs.hela import cell as host
from runs.hela import fuel, metabolism

from .adapter import LEDGER
from .clearance import AA_PER_ATP, UB_PER_CHAIN
from .material import DNA_PER_BIRTH
from .network import CHARGING, EXT, GSH, NR, PC, REUSE, STORES, D, J, R
from .port import fixture, mapping
from .supply import ASP
from .units import AA, E, H, L
from .units import MOLECULES_PER_FMOL as F

COMMON = (
    "time_h",
    "cells",
    "growth_h",
    "net_count_rate_h",
    "births_per_seed",
    "removed_per_seed",
    "protein_pg",
    "synthesis_pg_h",
    "degradation_pg_h",
    "new_protein_pg",
    "lost_protein_pg",
    "translation_aa_s",
    "engaged_ribosomes",
    "glucose_mM",
    "glutamine_mM",
    "medium_lactate_mM",
    "medium_pyruvate_mM",
    "intracellular_gln_mM",
    "intracellular_glu_mM",
    "cyt_atp_fmol",
    "matrix_atp_fmol",
    "energy_charge",
    "mRNA_synthesis_h",
    "glucose_in_fmol_h",
    "gln_in_fmol_h",
    "gls_fmol_h",
    "lactate_out_fmol_h",
    "oxygen_fmol_h",
    "net_glycolytic_atp_fmol_h",
    "oxidative_atp_fmol_h",
    "glucose_net_pmol",
    "glutamine_in_pmol",
    "lactate_out_pmol",
    "glycolytic_atp_fmol",
    "oxidative_atp_fmol",
    "translation_atp_fmol",
    "other_atp_fmol",
)
HOST_CHECKS = (
    "adenine_error_fmol",
    "energy_error_fmol",
    "translation_error_fmol",
    "protein_error_pg",
    "glutamine_error_pmol",
    "gln_carbon_error_pmol",
    "nitrogen_error_pmol",
    "carbon_error_pmol",
    "nadh_error_fmol",
    "population_error",
)


def host_columns(z):
    return {k: z.get(k) for k in COMMON}


def boundary_example(adapter, sample):
    """Human-readable port fixture. This does not invoke a second solver."""
    a = adapter
    t, x, u = sample.time_h, sample.state, sample.inputs
    flow = a.cell.rhs(t, x, u, expose=True).allocation
    d, r, plan = flow.boundary, flow.result, u.resources.plan
    return fixture(a.solver, d, plan, r)


def measure(adapter, sample):
    """Returns a compact trajectory row, balance row, and per-amino-acid ledger."""
    a, t, x, u = adapter, sample.time_h, sample.state, sample.inputs
    c, n, y = a.cell, a.net, a.y
    z = c.observe(t, x, u)
    roles = c.rhs(t, x, u, expose=True)
    allocation = roles.allocation
    d, res = allocation.boundary, allocation.result
    b = mapping(LEDGER, x[y.ledger])
    seed = c.well.initial_cells / 1000.0
    live = z["cells"] / 1000.0
    paths = x[y.paths]  # integrated using instantaneous viable counts
    medium = u.resources.feed.bath(x, y, n, d.volume_ml)
    # Keep signed concentrations for stock checks. The host saturations
    # regularize excursions to zero during a trial rate call.
    h, cond, volume = u.history, u.condition, d.volume_ml * 1e6
    host_medium = (
        cond.glucose_mM - (x[host.POS["glucose_net_pmol"]] - h.glucose) / volume,
        cond.glutamine_mM - (x[host.FUEL][fuel.J["glutamine_in_pmol"]] - h.glutamine) / volume,
        cond.lactate_mM + (x[host.POS["lactate_out_pmol"]] - h.lactate) / volume,
        cond.pyruvate_mM + (x[host.BIO][metabolism.J["pyruvate_out_pmol"]] - h.pyruvate) / volume,
    )
    # The host Q and E identity already includes mortality. For an
    # independent 20-residue check reconstruct formation by S @ path
    # extents, plus existing mitochondrial oxidation and residual transfer.
    supply = n.nonprotein @ paths
    # Host GLS is mitochondrial. Free glutamate is a shared fast pool.
    deamination = z["ammonium_pmol"] - z["GLS_pmol"]
    supply[E] += paths[J["GLS"]] - z["aspartate_out_pmol"] - deamination - b["unassigned_glu_pmol"]
    supply[ASP] += z["aspartate_out_pmol"]
    released = x[y.lost] - x[y.committed] + x[y.cleared]
    rec = a.policy.recycling * released
    waiting0 = a.initial[y.waiting]
    pending_errors = (
        waiting0[:-1] * seed
        + x[y.committed]
        - x[y.cleared]
        - x[y.removed_pending]
        - live * x[y.waiting][:-1]
    )
    ups = d.request.ups
    aa_error = seed * a.target + supply + rec - x[y.made] - x[y.removed] - live * d.pools
    # The extra withdrawals precede pyruvate. Count each once against
    # glucose carbon, including the ribose subsequently oxidized to CO2.
    checks = {k: z[k] for k in HOST_CHECKS if k in z}
    checks["carbon_error_pmol"] -= a.upstream @ paths
    checks["nadh_error_fmol"] += b["nadh_side_fmol"]
    q = host._currency(c.snapshot(x)[2])
    q0 = host._currency(c.snapshot(a.initial)[2])
    made = x[y.made].sum()
    retired = x[y.lost].sum()
    precursor = (
        seed * a.stock_target
        + n.stores @ paths
        - np.r_[x[y.polymerized], np.zeros(NR - 7)]
        - x[y.removed_stocks]
        - live * d.stocks
    )
    rna = paths[J["rA"]] + paths[J["reuseA"]] + x[y.polymerized][:3].sum()
    rna_loss = (
        b["retired_ribosomal_rna_pmol"] + b["retired_message_rna_pmol"] + b["other_rna_loss_pmol"]
    )
    dna = x[y.polymerized][3:].sum()
    births = z.get("births_per_seed", z["population"] - 1.0) * seed
    r0 = a.structure.rrna
    m0 = a.initial_message
    phase = c.snapshot(x)[0]
    mrna = a.message_stock(x, phase[0])
    rrna = a.structure.rrna * phase[2, a.structure.r]
    checks.update(
        induced_energy_error_pmol=(
            b["atp_induced_pmol"]
            - a.policy.bulk_atp_per_bond * (b["induced_residues_pmol"] - b["induced_chains_pmol"])
        ),
        retirement_error_pg_h=d.request.loss_pg_h - roles.expression.degraded_pg_h,
        lysosomal_albumin_error_pmol=(
            paths[J["whole_albumin_in"]]
            - paths[J["whole_albumin_digest"]]
            - b["removed_albumin_pmol"]
            - live * x[y.albumin]
        ),
        pending_error_pmol=max(abs(pending_errors)),
        pending_chains_error_pmol=(
            waiting0[-1] * seed
            + b["committed_chains_pmol"]
            - b["cleared_chains_pmol"]
            - b["removed_pending_chains_pmol"]
            - live * x[y.waiting][-1]
        ),
        UPS_processing_error_pmol=b["atp_processing_pmol"] - x[y.cleared].sum() / AA_PER_ATP,
        UPS_activation_error_pmol=b["tagging_AMP_pmol"] - UB_PER_CHAIN * b["cleared_chains_pmol"],
        min_pending_fmol=min(x[y.waiting]),
        GSH_balance_error_pmol=precursor[GSH],
        precursor_error_pmol=float(np.max(np.abs(precursor))),
        min_precursor_fmol=min(d.stocks),
        residue_error_pmol=float(np.max(np.abs(aa_error))),
        mt_incorporation_error_pmol=float(
            np.max(
                np.abs(
                    x[y.made]
                    - paths[CHARGING]
                    - (made - paths[CHARGING].sum()) * a.composition.mt[0]
                )
            )
        ),
        incorporation_error_pmol=made - b["host_aa_pmol"],
        glutamine_exchange_error_pmol=n.q_in @ paths - z["glutamine_in_pmol"],
        ammonia_error_pmol=z["ammonium_pmol"] - paths[J["GLUL_Q"]] - paths[J["NH3_exit"]],
        gls_error_pmol=paths[J["GLS"]] - z["GLS_pmol"],
        atp_incorporation_error_pmol=4 * made - b["atp_protein_pmol"],
        atp_paths_error_pmol=n.charge @ paths - b["atp_paths_pmol"],
        path_AMP_error_pmol=n.amp_release @ paths - b["path_AMP_pmol"],
        tagging_AMP_error_pmol=b["atp_tagging_pmol"] - 2.0 * b["tagging_AMP_pmol"],
        cyt_AMP_error_pmol=(
            c.snapshot(a.initial)[2].cyt_amp * seed
            + made
            + b["path_AMP_pmol"]
            + b["tagging_AMP_pmol"]
            + b["host_AK_pmol"]
            + b["amp_added_pmol"]
            - z["cyt_amp_fmol"] * live
        ),
        charge_error_pmol=(
            q0 * seed
            + b["atp_made_pmol"]
            - b["atp_background_pmol"]
            - b["atp_protein_pmol"]
            - b["atp_paths_pmol"]
            - b["atp_salvage_pmol"]
            - b["atp_processing_pmol"]
            - b["atp_tagging_pmol"]
            - b["atp_induced_pmol"]
            + b["charge_added_pmol"]
            - q * live
        ),
        oxygen_error_pmol=(
            b["oxygen_pmol"]
            - z["glucose_oxygen_pmol"]
            - z["gln_oxygen_pmol"]
            - z["reserve_oxygen_pmol"]
        ),
        oxygen_offer_error_pmol=b["host_oxygen_offer_pmol"]
        - b["oxygen_pmol"]
        - 0.5 * b["shuttle_to_path_pmol"],
        atp_offer_error_pmol=b["host_atp_offer_pmol"] - b["foregone_atp_pmol"] - b["atp_made_pmol"],
        matrix_nadh_error_pmol=n.shuttle_use @ paths - b["shuttle_to_path_pmol"],
        glucose_oxygen_error_pmol=(
            z["glucose_oxygen_pmol"]
            - 2.5 * z["oxidized_pyruvate_pmol"]
            - 0.5
            * (b["shuttle_NADH_pmol"] - b["shuttle_to_path_pmol"] + a.solver.respiratory @ paths)
        ),
        formyl_error_pmol=n.formyl @ paths,
        rna_error_pmol=rna - b["mrna_pmol"] - b["rrna_pmol"] - b["other_rna_pmol"],
        ribose_error_pmol=n.ribose @ paths,
        ribose_carbon_error_pmol=(n.ribose_carbon - 5 * n.prps) @ paths - paths[J["ox_R5"]],
        rrna_stock_error_pmol=(
            r0 * seed
            + b["rrna_pmol"]
            - b["retired_ribosomal_rna_pmol"]
            - b["removed_ribosomal_rna_pmol"]
            - rrna * live
        ),
        mrna_stock_error_pmol=(
            m0 * seed
            + b["mrna_pmol"]
            - b["retired_message_rna_pmol"]
            - b["removed_message_rna_pmol"]
            - mrna * live
        ),
        bulk_rna_error_pmol=(
            a.structure.other * seed
            + b["other_rna_pmol"]
            - b["other_rna_loss_pmol"]
            - b["removed_other_rna_pmol"]
            - x[y.other_rna] * live
        ),
        dna_error_pmol=dna - DNA_PER_BIRTH * births,
        pc_stock_error_pmol=(
            a.structure.pc * seed
            + paths[PC]
            - b["pc_loss_pmol"]
            - b["removed_pc_pmol"]
            - live * x[y.pc]
        ),
        palmitate_error_pmol=n.fa_balance @ paths,
        pc_use_error_pmol=paths[PC] - b["membrane_growth_pmol"] - b["membrane_repair_pmol"],
        growth_pc_error_pmol=b["membrane_growth_pmol"] - a.structure.pc * births,
        min_reuse_margin_fmol_h=min(d.request.available_nmp - res.paths[REUSE]),
        min_medium_mM=min(min(medium), *host_medium),
        min_free_aa_fmol=min(d.pools),
        min_energy_fmol=z["min_energy_fmol"],
        min_metabolite_fmol=z["min_metabolites_fmol"],
        min_flux_margin_fmol_h=res.min_margin,
    )
    # The host channel now includes DHODH and lipogenic oxygen. Report
    # its actual decomposition in this projection.
    dhodh = 0.5 * a.solver.dhodh @ paths
    lipogenic = 0.5 * n.extra_nadh @ paths
    row = dict(
        **host_columns(z),
        sterol_mM=medium[EXT["sterol"]],
        sterol_pmol=paths[J["whole_bath_sterol"]],
        riboflavin_mM=medium[EXT["riboflavin"]],
        riboflavin_pmol=paths[J["whole_bath_riboflavin"]],
        nicotinamide_pmol=paths[J["whole_bath_nicotinamide"]],
        inositol_pmol=paths[J["whole_bath_inositol"]],
        full_asparagine_net_pmol=paths[J["whole_aa_N"]],
        full_glutamine_net_pmol=paths[J["whole_aa_Q"]],
        full_glutamate_net_pmol=paths[J["whole_aa_E"]],
        cyt_adp_fmol=z["cyt_adp_fmol"],
        cyt_amp_fmol=z["cyt_amp_fmol"],
        leucine_mM=medium[EXT["L"]],
        leucine_free_fmol=d.pools[L],
        leucine_in_fmol_h=res.exchange[EXT["L"]],
        leucine_in_pmol=n.external[EXT["L"]] @ paths,
        leucine_incorporated_pmol=x[y.made][L],
        methionine_incorporated_pmol=x[y.made][AA.index("M")],
        requested_aa_s=d.request.raw_aa.sum() * F / H,
        pre_gem_aa_s=d.request.aa.sum() * F / H,
        gem_factor=res.scale,
        rna_factor=res.transcription,
        renewal_factor=res.renewal,
        repair_factor=res.repair,
        requested_limits="|".join(res.requested_limits),
        reserve_O2_fmol=c.snapshot(x)[2].reserve_oxygen_equivalent,
        charged_cyt_pmol=paths[CHARGING].sum(),
        mitochondrial_incorporation_pmol=made - paths[CHARGING].sum(),
        cytosolic_aa_s=res.paths[CHARGING].sum() * F / H,
        charged_L_fmol_h=res.paths[J["charge_L"]],
        active_constraints="|".join(res.limiting),
        incorporated_pmol=made,
        retired_pmol=retired,
        recycled_pmol=rec.sum(),
        unrecovered_pmol=released.sum() - rec.sum(),
        liberated_pmol=released.sum(),
        ups_committed_pmol=x[y.committed].sum(),
        ups_cleared_pmol=x[y.cleared].sum(),
        ups_pending_fmol=ups.pending.sum(),
        ups_pending_chains_fmol=ups.pending_chains,
        ups_removed_pmol=x[y.removed_pending].sum(),
        ups_active_ends=ups.active_ends,
        ups_occupied_ends=ups.occupied_ends,
        ups_core_copies=ups.core_copies,
        ups_cap_copies=ups.cap_copies,
        uba1_sites=ups.uba1_sites,
        ups_cleared_fmol_h=ups.cleared.sum(),
        ups_committed_fmol_h=ups.committed.sum(),
        pathway_ATP_fmol_h=res.fuel_draw,
        background_ATP_fmol_h=res.fixed_atp,
        retirement_ATP_fmol_h=d.request.retirement_cost,
        translation_ATP_fmol_h=res.made.sum() * 4,
        total_ATP_supply_fmol_h=d.atp_made - res.foregone_atp,
        shuttle_to_path_fmol_h=res.diverted_nadh,
        foregone_atp_fmol_h=res.foregone_atp,
        nnt_gradient_ATP_pmol=n.gradient @ paths,
        nnt_pmol=n.nnt @ paths,
        rna_fmol_h=res.paths[J["rA"]] + res.paths[J["reuseA"]] + res.polymerized[:3].sum(),
        dna_fmol_h=res.polymerized[3:].sum(),
        pc_fmol_h=res.paths[PC],
        # In the unchanged host these counters record gross production
        # and signed amide use. Split them for extracellular comparisons.
        ammonia_mM=medium[EXT["NH3"]],
        ammonia_made_pmol=z["ammonium_pmol"] - paths[J["whole_bath_NH3"]],
        ammonia_released_pmol=paths[J["NH3_exit"]] - paths[J["whole_bath_NH3"]],
        glutamine_made_pmol=paths[J["GLUL_Q"]],
        glutamine_made_fmol_h=res.paths[J["GLUL_Q"]],
        amide_donated_pmol=z["amide_nitrogen_pmol"] + paths[J["GLUL_Q"]],
        GSH_made_pmol=paths[J["GSH_make"]],
        GSH_exported_pmol=paths[J["GSH_exit"]],
        GSH_synthesis_fmol_h=res.paths[J["GSH_make"]],
        GSH_medium_mM=medium[EXT["GSH"]],
        ASCT2_exchange_pmol=paths[a.solver.asct.columns].sum(),
        ASCT2_factor=res.exchange_factor,
        lysosomal_albumin_fmol=x[y.albumin],
        albumin_mM=medium[EXT["albumin"]],
        albumin_entry_pmol=paths[J["whole_albumin_in"]],
        albumin_digested_pmol=paths[J["whole_albumin_digest"]],
        albumin_leucine_pmol=64 * paths[J["whole_albumin_digest"]],
        lysosome_protons_pmol=paths[J["whole_lysosome_H"]],
        autophagy_signal=x[y.induction],
        autophagy_target=d.request.bulk.drive,
        sesn2_active=d.request.bulk.sesn2,
        atg7_active=d.request.bulk.atg7,
        atg_complex=d.request.bulk.assembled,
        induced_protein_pg_h=d.request.bulk.pg_h,
        ASCT2_net_gln_pmol=n.q_in[a.solver.asct.columns] @ paths[a.solver.asct.columns],
        gtp_cycling_fmol_h=res.made.sum() * 2,
        rna_supplied_pmol=paths[R].sum() + paths[REUSE].sum(),
        dna_supplied_pmol=paths[D].sum(),
        **mapping([k + "_fmol" for k in STORES], d.stocks),
        pc_free_and_membrane_fmol=x[y.pc],
        other_rna_fmol=x[y.other_rna],
        rna_pmol=rna,
        de_novo_rna_pmol=paths[R].sum(),
        reused_rna_pmol=paths[REUSE].sum(),
        discarded_rna_pmol=rna_loss - paths[REUSE].sum(),
        dna_pmol=dna,
        pc_pmol=paths[PC],
        choline_mM=medium[EXT["Cho"]],
        fatty_acid_mM=medium[EXT["FA"]],
        glucose_O2_pmol=z["glucose_oxygen_pmol"] - dhodh - lipogenic - n.aux_o2 @ paths,
        whole_network_O2_pmol=n.aux_o2 @ paths,
        whole_network_ATP_pmol=paths[J["whole_ATP"]] + paths[J["whole_ATP_m"]],
        DHODH_O2_pmol=dhodh,
        lipogenic_O2_pmol=lipogenic,
        gln_O2_pmol=z["gln_oxygen_pmol"],
        reserve_O2_pmol=z["reserve_oxygen_pmol"],
        g6p_to_ribose_pmol=paths[J["ox_R5"]],
        f6p_to_ribose_pmol=2 * paths[J["nonox_R5"]],
        gap_to_ribose_pmol=paths[J["nonox_R5"]],
        oxidative_R5P_pmol=paths[J["ox_R5"]],
        nonoxidative_R5P_pmol=3 * paths[J["nonox_R5"]],
        nucleotide_PRPP_pmol=n.prps @ paths,
        TKT_turnovers_pmol=2 * paths[J["nonox_R5"]],
        oxidative_PPP_NADPH_pmol=2 * paths[J["ox_R5"]],
        oxidative_PPP_CO2_pmol=paths[J["ox_R5"]],
        dhap_to_pc_pmol=paths[J["PC"]],
        pg3_to_serine_pmol=paths[J["PHGDH_S"]],
        pyruvate_to_alanine_pmol=paths[J["ALT_A"]],
        pyruvate_to_FA_pmol=8 * paths[J["FASN_FA"]],
        FA_made_pmol=paths[J["FASN_FA"]],
        FA_imported_pmol=paths[J["FA_entry"]] + paths[J["whole_bath_FA"]],
        FA_NADPH_pmol=14 * paths[J["FASN_FA"]],
        FA_ATP_pmol=15 * paths[J["FASN_FA"]],
        serine_to_purines_pmol=paths[J["serine_C1"]],
        formate_input_pmol=-n.row("formate[c]") @ paths,
        net_NADPH_c_pmol=n.nadph @ paths,
        NADPH_m_external_pmol=-n.row("NADPH[m]") @ paths,
        **b,
    )
    gross_in = n.external @ paths
    residues = []
    for i, k in enumerate(AA):
        residues.append(
            dict(
                amino_acid=k,
                medium_mM=d.gln_mm if k == "Q" else medium[EXT[k]],
                free_fmol=d.pools[i],
                uptake_fmol_h=res.gln_in if k == "Q" else res.exchange[EXT[k]],
                incorporation_fmol_h=res.made[i],
                returned_fmol_h=d.request.returned[i],
                uptake_pmol=z["glutamine_in_pmol"] if k == "Q" else gross_in[EXT[k]],
                charged_cyt_pmol=paths[CHARGING[i]],
                mitochondrial_pmol=x[y.made][i] - paths[CHARGING[i]],
                incorporated_pmol=x[y.made][i],
                retired_pmol=x[y.lost][i],
                pending_fmol=ups.pending[i],
                ups_committed_pmol=x[y.committed][i],
                ups_cleared_pmol=x[y.cleared][i],
                liberated_pmol=released[i],
                pending_error_pmol=pending_errors[i],
                returned_pmol=rec[i],
                removed_free_pmol=x[y.removed][i],
                net_nonprotein_input_pmol=supply[i],
                free_balance_error_pmol=aa_error[i],
            )
        )
    for k in (name for name in EXT if name not in AA):
        residues.append(
            dict(
                amino_acid=k,
                medium_mM=medium[EXT[k]],
                uptake_fmol_h=res.exchange[EXT[k]],
                uptake_pmol=gross_in[EXT[k]],
            )
        )
    return row, checks, residues
