"""Conditional ranges and alternate supply calculations at a common HeLa state."""

import json
from dataclasses import asdict, dataclass, replace

import numpy as np
from scipy import sparse as sp

from runs.hela_gem.files import write_csv, write_json
from runs.hela_gem.genome import minimize
from runs.hela_gem.genome_input import LOADS
from runs.hela_gem.host_flux import panel_exchanges
from runs.hela_gem.network import EXT, TASKS, TRANSFERS, J
from runs.hela_gem.port import open_solver, request
from runs.hela_gem.supply import Supply
from runs.hela_gem.units import MOLECULES_PER_FMOL as F
from runs.hela_gem.units import H

PROBES = (
    "MAR03903",  # ASNS
    "MAR09802",  # glutaminase 2
    "MAR04109",  # alanine transamination
    "MAR08971",  # oxidative PPP
    "MAR04501",  # TKT
    "MAR04052",  # PRPP
    "MAR07285",  # dolichol core transfer
    "MAR09285",  # unesterified cholesterol exchange
    "MAR09143",  # riboflavin exchange
    "MAR09083",  # choline exchange
    "MAR00611",  # palmitate exchange
    "MAR09035",  # linoleate exchange
)


def frozen(out, policy):
    folder = out / "matched"
    solver = open_solver(json.loads((folder / "mapping.json").read_text()))
    if solver.policy != policy or not policy.genome:
        raise ValueError("Supply the matched full-model run with this policy")
    points = json.loads((folder / "boundary.json").read_text())
    return solver, {k: request(solver, v["inputs"]) for k, v in points.items()}


def rates(solver, d):
    plan = solver.plan(d)
    return solver.allocate(d, plan)


@dataclass(frozen=True)
class Envelope:
    """Alternate steady-state solutions under one realized workload."""

    base: np.ndarray
    selected: np.ndarray
    price: np.ndarray
    eq: sp.csc_matrix
    rhs: np.ndarray
    ine: sp.csc_matrix
    caps: np.ndarray
    upper: np.ndarray
    optimum: np.ndarray

    def flux(self, objective):
        scale = 100.0
        z = minimize(
            objective, self.eq, self.rhs * scale, self.ine, self.caps * scale, self.upper * scale
        )
        if not z.success:
            raise RuntimeError(f"Alternative route failed: {z.message}")
        return z.x / scale

    def check(self, v):
        errors = {
            "max_balance_residual": float(np.max(abs(self.eq @ v - self.rhs))),
            "max_budget_excess": float(max(0.0, np.max(self.ine @ v - self.caps))),
            "max_bound_excess": float(max(0.0, np.max(v - self.upper), -np.min(v))),
        }
        if max(errors.values()) > 1.0e-6:
            raise ArithmeticError(
                f"Alternative exceeds a fixed service or resource bound: {errors}"
            )
        return errors


def envelope(solver, d, actual):
    """Full LP ranges with realized chemical services and cytosolic bridges fixed.

    This cross-check uses the complete directional and complex variables.
    Alternative internal flows may share intermediates across simultaneous
    jobs. Only the full-layer rows vary. Kinetic panel turnover, external
    oxygen, client stoichiometry and all intracellular transfers stay fixed.
    Other nutrients are restricted to their actual remaining availability.
    """
    g = solver.genome
    s, e = g.s, g.sites
    q = actual.genome
    v = np.zeros(g.ncol)
    for j, row in q.choices:
        v[j] = row @ actual.paths[TASKS]
    lin = solver.constraints(d)
    x = solver.decision(d, actual)
    price, upper, caps = g.problem(d, lin)
    price = price[: g.ncol]
    upper = upper[: g.ncol]
    caps[: e.offset] -= lin.cost[: e.offset] @ x
    native_start = e.cost.shape[0]
    caps[native_start + g.projected] -= solver.gross_paths @ actual.paths
    base = actual.paths.copy()
    base[TRANSFERS] = 0.0
    paid = np.maximum(solver.net.external @ base, 0.0)
    for k, j in g.entry:
        if k != "O2":
            upper[j] -= paid[EXT[k]]
    if g.fats:
        caps[-1] -= paid[EXT["FA"]]
    # The accepted point may spend a short-term draw in the kinetic
    # panel. Do not ask it to repeat that transient for two hours.
    # Admit the realized instant and prevent any further overdraft.
    upper = np.maximum(upper, v)
    ine = g.ine[:, : g.ncol]
    caps = np.maximum(caps, ine @ v)
    eq = sp.vstack((e.s, e.incidence[[s.rx["MAR09048"], s.rx["MAR09730"]]]), format="csc")
    rhs = eq @ v
    nominal = price @ v
    scale = 100.0
    optimum = minimize(price, eq, rhs * scale, ine, caps * scale, upper * scale)
    if not optimum.success:
        raise RuntimeError(optimum.message)
    penalty = 1.01 * nominal + 1.0e-8
    ine = sp.vstack((ine, sp.csr_matrix(price[None, :])), format="csc")
    caps = np.r_[caps, penalty]
    return Envelope(base, v, price, eq, rhs, ine, caps, upper, optimum.x / scale)


def alternatives(solver, d, actual):
    g = solver.genome
    s, e = g.s, g.sites
    bound = envelope(solver, d, actual)
    base = bound.base
    selected = e.incidence @ bound.selected
    rows = []
    fixed = solver.net.signed_reactions(base)
    for j, _, row in panel_exchanges(s, solver.net):
        fixed[s.ids[j]] = row @ base
    for rid in PROBES:
        j = s.rx[rid]
        objective = e.incidence[j].toarray().ravel()
        values = []
        for sign in (1.0, -1.0):
            v = bound.flux(sign * objective)
            bound.check(v)
            values.append(objective @ v)
        low, high = values
        if selected[j] < low - 1.0e-6 or selected[j] > high + 1.0e-6:
            raise ArithmeticError(f"{rid} selected point outside its feasible range")
        rows.append(
            dict(
                reaction_id=rid,
                name=s.names[j],
                time_h=d.time_h,
                fixed_panel_fmol_h=fixed.get(rid, 0.0),
                full_min_fmol_h=low,
                full_selected_fmol_h=selected[j],
                full_max_fmol_h=high,
                total_min_fmol_h=low + fixed.get(rid, 0.0),
                total_selected_fmol_h=selected[j] + fixed.get(rid, 0.0),
                total_max_fmol_h=high + fixed.get(rid, 0.0),
            )
        )
    return rows, dict(
        selected_price=bound.price @ bound.selected,
        minimum_joint_price=bound.price @ bound.optimum,
        permitted_price=bound.caps[-1],
        columns=g.ncol,
        fixed_balances=bound.eq.shape[0],
    )


def variability(out, *, policy, interval, rtol, report):
    solver, points = frozen(out, policy)
    details = {}
    rows = []
    for case in ("fed", "depleted"):
        report(f"Whole-network variability at {case} boundary")
        d = points[case]
        sub, stats = alternatives(solver, d, rates(solver, d))
        rows.extend(dict(case=case, **row) for row in sub)
        details[case] = stats
        write_csv(out / "full_ranges.csv", rows)
    write_json(
        out / "full_ranges.json",
        dict(
            units="Signed fmol per living cell per hour, positive in the reaction's source direction.",
            fixed="Realized demands and all net intracellular bridges, effective host and kinetic panel decisions, oxygen draw and albumin capture. All substrate and enzyme budgets apply after prior occupancy.",
            objective="Allow up to 101% of the selected gross flux and occupancy cost for full-network reactions at that instant. Chemical intermediates may be shared between clients in this envelope.",
            interpretation="Each endpoint is a different constrained optimum. These are conditional alternatives, not simultaneous choices, confidence intervals or predictions of downstream changes. Near-optimal solutions can include cycles.",
            cases=details,
        ),
    )


def diagnostics(out, *, policy, interval, rtol, report):
    """Change one assumption at the same fed 8 h state, prior to adaptation."""
    source, points = frozen(out, policy)
    d = points["fed"]
    settings = dict(
        reference={},
        panel_only=dict(genome=False),
        allow_release_charge=dict(allow_charge_residuals=True),
        release_lipids=dict(lipid_profile="release"),
        kjellberg_lipids=dict(lipid_profile="kjellberg"),
        huang_lipids=dict(lipid_profile="huang"),
        no_companion_lipids=dict(membrane_complement=0.0),
        no_cofactor_expansion=dict(coenzyme_scale=0.0),
        no_detected_glycans=dict(glycan_occupancy=0.0),
        full_detected_occupancy=dict(glycan_occupancy=1.0),
        upstream_glycan_rules=dict(release_glycan_rules=True),
        raw_transfer_rates=dict(glycan_assay=False),
        no_ecmodel=dict(ecmodel=False, glycan_assay=False),
        unknowns_inactive=dict(unassigned_enzymes=0.0),
        lower_unknown_stock=dict(unassigned_enzymes=0.01),
        lower_stock_strict_DPM=dict(unassigned_enzymes=0.01, dpm_pair=0.0),
        DPM2_inactive=dict(enzyme_fractions="DPM2=0"),
        DPM2_strict_inactive=dict(enzyme_fractions="DPM2=0", dpm_pair=0.0),
        DPM1_inactive=dict(enzyme_fractions="DPM1=0"),
        no_proton_efflux=dict(lysosomal_protons_s=0.0),
        more_unknown_stock=dict(unassigned_enzymes=0.10),
        UAP1_inactive=dict(enzyme_fractions="UAP1=0"),
        both_hexosamine_enzymes_inactive=dict(enzyme_fractions="UAP1=0,UAP1L1=0"),
        NPC1L1_inactive=dict(enzyme_fractions="NPC1L1=0"),
    )
    observations = []
    for case, delta in settings.items():
        report(f"Instantaneous supply, {case}")
        solver = Supply(source.enzyme, replace(policy, **delta)) if delta else source
        r = rates(solver, d)
        genome = r.genome
        active = {}
        if genome is not None:
            active = genome.reactions(r.paths[TASKS])
        z = dict(
            case=case,
            time_h=d.time_h,
            translation_aa_s=r.made.sum() * F / H,
            growth_h=r.growth,
            protein_fraction=r.scale,
            transcription_fraction=r.transcription,
            repair_fraction=r.repair,
            ATP_path_fmol_h=r.fuel_draw,
            O2_full_fmol_h=solver.net.aux_o2 @ r.paths,
            sterol_fmol_h=r.exchange[EXT["sterol"]],
            riboflavin_fmol_h=r.exchange[EXT["riboflavin"]],
            N_glycan_transfer_fmol_h=active.get("MAR07285", 0.0),
            dolichol_P_mannose_fmol_h=active.get("MAR07271", 0.0),
            albumin_fmol_h=active.get("MAR05259", 0.0),
            proton_efflux_fmol_h=r.paths[J["whole_lysosome_H"]],
            full_ASNS_fmol_h=active.get("MAR03903", 0.0),
            kinetic_ASNS_fmol_h=r.paths[J["ASNS_N"]],
            limits=" | ".join(r.limiting),
            attempted_limits=" | ".join(r.requested_limits),
        )
        if genome is not None:
            for i, k in enumerate(LOADS):
                z[k + "_isolated_fraction"] = genome.feasible[i]
        observations.append(z)
        write_csv(out / "genome_diagnostics.csv", observations)
    write_json(
        out / "genome_diagnostics.json",
        dict(
            units="Rates at time 8 h, fmol per live cell per hour unless specified",
            scope="Recalculate the same accepted fed state without subsequent adaptation. Unknowns inactive is an extreme scenario. Obligatory jobs may shut down if no route remains.",
            base=asdict(policy),
            delta=settings,
        ),
    )
