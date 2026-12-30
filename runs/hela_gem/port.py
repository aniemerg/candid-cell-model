"""Exchange named resource requests without a HeLa state vector.

The live adapter is the sole translator from the current packed state.
The portable interface below takes the same inputs at one known instant.
"""

import json
from dataclasses import asdict
from hashlib import sha256

import numpy as np

from .autophagy import Bulk
from .clearance import Processing
from .enzymes import Catalog, Group
from .host_flux import panel_exchanges
from .material import CLIENTS, Boundary, Policy, Requests
from .network import BATH, CHARGING, NAMES, STORES, TASKS, J
from .supply import LIMITED, Supply
from .units import AA, E, H, Q
from .units import MOLECULES_PER_FMOL as F


def mapping(keys, values):
    return {k: float(v) for k, v in zip(keys, values, strict=True)}


def projection(solver):
    """Catch a changed subset or path mapping within the same upstream release."""
    h = sha256(json.dumps(solver.net.meta, sort_keys=True).encode())
    h.update(json.dumps(NAMES).encode())
    h.update(solver.net.paths.astype("<f8").tobytes())
    if solver.genome is not None:
        g = solver.genome
        for a in (g.eq, g.sites.cost):
            for values in (a.indices, a.indptr, a.data):
                h.update(values.tobytes())
        h.update(g.sites.available.tobytes())
        h.update(g.bound.tobytes())
        h.update(g.price.tobytes())
        h.update(json.dumps(g.sites.owner).encode())
    return h.hexdigest()


def configuration(solver):
    return dict(
        network=solver.net.meta["revision"],
        source_sha256=solver.net.meta["sha256"],
        policy=asdict(solver.policy),
        groups=[asdict(k) for k in solver.enzyme.groups],
        groups_unit="chain copies and turnovers per active site per second (PDC per assembled core)",
        schema=2,
        projection_sha256=projection(solver),
    )


def open_solver(configuration):
    """Build fixed pathway coefficients once, without creating a cell."""
    groups = [Group(**r) for r in configuration["groups"]]
    solver = Supply(Catalog(groups), Policy(**configuration["policy"]))
    if (
        configuration["schema"] != 2
        or configuration["network"] != solver.net.meta["revision"]
        or configuration["source_sha256"] != solver.net.meta["sha256"]
        or configuration["projection_sha256"] != projection(solver)
    ):
        raise ValueError("Expected a matching Human-GEM projection")
    return solver


def array(names, data):
    if set(names) != data.keys():
        raise ValueError(f"Named quantities differ by {set(names) ^ data.keys()}")
    out = np.array([data[k] for k in names], dtype=float)
    if not np.isfinite(out).all():
        raise ValueError("Invalid quantity")
    return out


def request(solver, values):
    """Convert the named contract to an immutable, per-living-cell request."""
    v = dict(values)
    for k in ("pools", "target"):
        v[k] = array(AA, v[k])
    for k in ("stocks", "stock_target"):
        v[k] = array(STORES, v[k])
    for k in ("active", "capacity"):
        v[k] = array(solver.enzyme.names, v[k])
    v["medium_mm"] = array(BATH, v["medium_mm"])
    r = dict(v["request"])
    for k in ("raw_aa", "aa", "cyt_aa", "retired", "returned"):
        r[k] = array(AA, r[k])
    for k in ("message", "ribosomal", "retired_rna", "available_nmp"):
        r[k] = array("ACGU", r[k])
    processing = dict(r["ups"])
    for k in ("pending", "committed", "cleared"):
        processing[k] = array(AA, processing[k])
    r["ups"] = Processing(**processing)
    bulk = dict(r["bulk"])
    bulk["residues"] = array(AA, bulk["residues"])
    r["bulk"] = Bulk(**bulk)
    v["request"] = Requests(**r)
    return Boundary(**v)


def decide(solver, values, *, ranges=True):
    """Route at an accepted boundary and allocate against its current stocks."""
    d = request(solver, values)
    plan = solver.plan(d, ranges=ranges)
    return fixture(solver, d, plan, solver.allocate(d, plan))


def budgets(solver, d, r):
    """Recover the applied constraints, including work absent from S.

    Costs on competitive carriers are in saturated-site equivalents.
    For a free solute, resources include concurrent formation. NADPH
    has no stored component. Rows with no current use remain identifiable.
    """
    lin = solver.constraints(d, r.genome)
    x = solver.decision(d, r)
    sources, sinks, initial = solver.draws(d, lin)
    used = np.r_[lin.cost @ x, sinks @ x]
    offered = np.r_[lin.limit, initial + sources @ x]
    names = (*lin.names, *("free " + a for a in LIMITED))
    if len(set(names)) != len(names):
        raise ValueError("Ambiguous resource name")
    gross = solver.enzyme.usage @ r.paths
    if r.genome is not None:
        gross += r.genome.shared @ r.paths[TASKS]
    # One rapidly cycling GTP pair per ribosomal elongation. This
    # capacity appears only here and in the NME row, not as a new charge.
    gross[solver.enzyme.i["NME"]] += 2 * r.made.sum()
    return {
        name: dict(
            units="fmol site seconds/cell/h" if "[ENSG" in name else "fmol/cell/h",
            cost=float(use),
            available=float(cap),
            path_turnovers=float(gross[i]) if i < len(gross) else None,
            unsaturated_capacity=float(d.capacity[i]) if i < len(gross) else None,
            affected_request=name in r.requested_limits,
            binding=name in r.limiting,
            fully_used=bool(use > 0.0 and abs(use - cap) < 1.0e-7),
        )
        for i, (name, use, cap) in enumerate(zip(names, used, offered, strict=True))
    }


def budget_rows(fixtures):
    for name, sample in fixtures.items():
        for k, row in sample["budgets"].items():
            yield dict(
                case=name,
                time_h=sample["inputs"]["time_h"],
                resource=k,
                units=row["units"],
                cost_fmol_h=row["cost"],
                available_fmol_h=row["available"],
                unused_fmol_h=row["available"] - row["cost"],
                path_turnovers_fmol_h=row["path_turnovers"],
                before_host_and_saturation_fmol_h=row["unsaturated_capacity"],
                affected_request=row["affected_request"],
                binding=row["binding"],
                fully_used=row["fully_used"],
            )


def fixture(solver, d, plan, r):
    n = solver.net
    extra = r.genome.reactions(r.paths[TASKS]) if r.genome is not None else {}
    signed = n.signed_reactions(r.paths)
    if r.genome is not None:
        s = solver.genome.s
        for j, _, row in panel_exchanges(s, n):
            value = row @ r.paths
            if value:
                signed[s.ids[j]] = float(value)
    for rid, flux in extra.items():
        signed[rid] = signed.get(rid, 0.0) + flux
    inputs = asdict(d)
    inputs["pools"] = mapping(AA, d.pools)
    inputs["target"] = mapping(AA, d.target)
    inputs["stocks"] = mapping(STORES, d.stocks)
    inputs["stock_target"] = mapping(STORES, d.stock_target)
    inputs["medium_mm"] = mapping(BATH, d.medium_mm)
    inputs["active"] = mapping(solver.enzyme.names, d.active)
    inputs["capacity"] = mapping(solver.enzyme.names, d.capacity)
    for key in ("raw_aa", "aa", "cyt_aa", "retired", "returned"):
        inputs["request"][key] = mapping(AA, inputs["request"][key])
    for key in ("pending", "committed", "cleared"):
        inputs["request"]["ups"][key] = mapping(AA, inputs["request"]["ups"][key])
    inputs["request"]["bulk"]["residues"] = mapping(AA, d.request.bulk.residues)
    for name in ("message", "ribosomal", "retired_rna", "available_nmp"):
        inputs["request"][name] = mapping("ACGU", inputs["request"][name])
    return dict(
        units=dict(
            time="h",
            amount="fmol/living cell",
            rate="fmol/living cell/h",
            volume="mL",
            whole_pl="pL",
            amino_pl="pL",
            medium="mM",
            active="competent sites/living cell",
            capacity="fmol/living cell/h",
            intervals="continuous hourly rates at accepted boundaries",
            pools="intracellular, fmol/living cell before any growth dilution",
            pending="inactive residues and chains in fmol/living cell",
            enzyme_shares="dimensionless",
            atp_per_o2="ATP equivalents/O2",
            protein="pg/living cell, pg/living cell/h",
            sign="positive uptake into cell for exchange, source direction for signed MAR rates",
            reaction_scope="Kinetic paths and full allocation, including kinetic bath exchanges when the complete matrix is loaded. The host reports its separate core glycolysis and remaining respiratory fluxes.",
            bulk_retired="normalized host protein stock/h by cohort",
            owner_scale="dimensionless effective protein amount per reference cohort",
            growth="gross h^-1",
            interconversion="3600 s/h; 1000 fmol/pmol",
        ),
        inputs=inputs,
        budgets=budgets(solver, d, r),
        frozen_plan=dict(
            horizon_h=d.interval_h,
            fraction=plan.forecast.tolist(),
            order=CLIENTS,
            rates=mapping(NAMES, plan.paths),
            ranges=plan.ranges,
        ),
        output=dict(
            live_ranges=solver.live_ranges(d, r) if plan.ranges else {},
            remaining_LAT1_capacity=r.spare_lat,
            charged_cytosolic=mapping(AA, r.paths[CHARGING]),
            actual_incorporation=mapping(AA, r.made),
            actual_aa_s=r.made.sum() * F / H,
            exchange={**mapping(BATH, r.exchange), "Q": r.gln_in},
            amino_change_before_dilution=mapping(AA, r.pool_change),
            stock_change_before_dilution=mapping(STORES, r.stock_change),
            polymerized=mapping(STORES[:7], r.polymerized[:7]),
            extra_protein_factor=r.scale,
            transcription_factor=r.transcription,
            growth_ceiling=r.growth,
            renewal_factor=r.renewal,
            repair_factor=r.repair,
            limits=r.limiting,
            requested_limits=r.requested_limits,
            asct_factor=r.exchange_factor,
            endocytosis_factor=r.capture_factor,
            lysosome_factor=r.digest_factor,
            lysosomal_albumin_change_before_dilution=(
                r.paths[J["whole_albumin_in"]] - r.paths[J["whole_albumin_digest"]]
            ),
            paths=mapping(NAMES, r.paths),
            signed_reactions=signed,
            whole_network_contribution=extra,
            whole_network_O2=n.aux_o2 @ r.paths,
            amide=r.amide,
            gross_amide_donation=r.amide + r.paths[J["GLUL_Q"]],
            ammonia_production=d.gls + d.deamination - r.paths[J["whole_bath_NH3"]],
            glutamine_synthesis=r.paths[J["GLUL_Q"]],
            assigned_nonprotein_ATP=r.fuel_draw,
            residual_ATP=r.fixed_atp,
            retirement_ATP=d.request.retirement_cost,
            induced_retirement_ATP=d.request.bulk.atp,
            induced_retirement=d.request.bulk.retired,
            translation_ATP=4 * r.made.sum(),
            glutamate_other=r.glutamate_other,
            NADH_diverted=r.diverted_nadh,
            foregone_oxidative_ATP=r.foregone_atp,
            actual_oxygen=d.oxygen_used - 0.5 * r.diverted_nadh,
            actual_ATP_made=d.atp_made - r.foregone_atp,
            redirects_C3=n.upstream @ r.paths,
            DHODH_O2=0.5 * solver.dhodh @ r.paths,
            charged_cytosol_ATP=d.basal_cyt + d.request.retirement_cost + n.cyt_cost @ r.paths,
            charged_matrix_ATP=d.basal_matrix + n.matrix_cost @ r.paths,
            non_translation_AMP=n.amp_release @ r.paths + d.request.tagging / 2,
            G6P=n.g6p @ r.paths,
            F6P=n.f6p @ r.paths,
            DHAP=n.dhap @ r.paths,
            GAP=n.gap @ r.paths,
            oxidative_R5P=r.paths[J["ox_R5"]],
            nonoxidative_R5P=3 * r.paths[J["nonox_R5"]],
            PRPP=n.prps @ r.paths,
            PG3=n.pg3 @ r.paths,
            net_NADH_c=n.nadh @ r.paths,
            pyruvate_to_alanine=r.paths[J["ALT_A"]],
            pyruvate_to_FA=8 * r.paths[J["FASN_FA"]],
            NADPH_c=n.nadph @ r.paths,
            lipogenic_O2=0.5 * n.extra_nadh @ r.paths,
            net_protein_Q=r.made[Q] - d.request.returned[Q],
            net_protein_E=r.made[E] - d.request.returned[E],
            pyruvate_oxidation=d.pyruvate_oxidized - 0.2 * solver.respiratory @ r.paths,
            replaces=[
                "fuel.Model.offer Q_SHARE/E_SHARE and 0.05 amide approximation",
                "net Q transport after LAT and ASCT2 exchange, nonoxidative Glu transfer",
                "part of cytosolic and matrix other ATP demand and pyruvate biosynthesis",
                "part of pyruvate oxidation O2, gross growth and RNA requests if constrained",
            ],
        ),
    )


def compact(case, f):
    """Selected columns for comparing a future adapter to this boundary."""
    d, z = f["inputs"], f["output"]
    req = d["request"]
    return dict(
        case=case,
        time_h=d["time_h"],
        horizon_h=d["interval_h"],
        cells=d["cells"],
        volume_mL=d["volume_ml"],
        glucose_mM=d["glucose_mm"],
        Q_mM=d["gln_mm"],
        L_mM=d["medium_mm"]["L"],
        oxygen_mM=d["oxygen_mm"],
        free_L_fmol=d["pools"]["L"],
        free_Q_fmol=d["pools"]["Q"],
        cyt_ATP_fmol=d["cyt_atp"],
        LAT1_sites=d["active"]["LAT1"],
        raw_aa_s=sum(req["raw_aa"].values()) * F / H,
        offered_aa_s=sum(req["aa"].values()) * F / H,
        actual_aa_s=z["actual_aa_s"],
        offer_L_fmol_h=req["aa"]["L"],
        recovery_L_fmol_h=req["returned"]["L"],
        uptake_L_fmol_h=z["exchange"]["L"],
        uptake_Q_fmol_h=z["exchange"]["Q"],
        incorporation_L_fmol_h=z["actual_incorporation"]["L"],
        free_L_net_before_dilution_fmol_h=z["amino_change_before_dilution"]["L"],
        translation_ATP_fmol_h=z["translation_ATP"],
        path_ATP_fmol_h=z["assigned_nonprotein_ATP"],
        processing_ATP_fmol_h=z["retirement_ATP"],
        residual_ATP_fmol_h=z["residual_ATP"],
        surplus_AMP_fmol_h=z["non_translation_AMP"],
        oxygen_fmol_h=z["actual_oxygen"],
        ATP_production_fmol_h=z["actual_ATP_made"],
        gross_growth_limit_h=z["growth_ceiling"],
        limiting="|".join(z["limits"]),
    )
