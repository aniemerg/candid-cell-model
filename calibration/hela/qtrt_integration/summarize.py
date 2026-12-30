"""Readouts of the connected ODEs. No kinetic parameters are fitted here."""

from math import log

import numpy as np
from scipy.integrate import cumulative_trapezoid, trapezoid

from .simulations import GENES
from .attribution import free_chains
from runs.hela.queuine import SPECIES, exchange

# The uncompressed cell.cli table includes many other systems. Keep a
# consistent numeric subset for comparing every experimental interval.
FIELDS = """
time_h cells growth_h ribosomes free_ribosomes engaged_ribosomes
immature_qtrt1_u free_qtrt1_u free_qtrt2_u inaccessible_qtrt1_u inaccessible_qtrt2_u
tgt_u catalytic_tgt_u tgt_pairing_u_h tgt_loss_u_h exchange_u_h exchange_pmol_h
medium_q_pmol q_uM imported_q_pmol exported_q_pmol released_guanine_pmol
fraction_His fraction_Asn fraction_Asp fraction_Tyr fraction_Asp_Q fraction_Tyr_Q
translation_aa_s translation_atp_fmol formed_residues energy_charge
protein_pg synthesis_pg_h degradation_pg_h adjusted_ready_u
""".split()
GENE_FIELDS = """
mrna mrna_synthesis_h mrna_degradation_h ribosomes starts_h chains chains_h ready_u_h
""".split()
NUCLEAR = """
recruited_h in_flight transit_dilution_h transit_change_h paused_copies elongating_copies
precursor_copies u2_bound_copies mature_copies export_bound_copies
""".split()


def project(trace, dose_at=0.0):
    """Preserve signed observed amounts. Missing nuclear states are blank."""
    rows = trace.rows()
    context = trace.cell.context
    p = trace.cell.profile.pulse
    for r in rows:
        # Replay the same four chemical rates using the exposed amounts
        # to compare their sum with the actual guanine flux. No second
        # exchange feeds the cell or consumes any of its stocks.
        free = [max(0.0, r[f"accessible_{g}_uM"]) for g in SPECIES]
        rates = exchange(
            max(0.0, r["q_uM"]),
            free,
            r["catalytic_tgt_u"],
            p.kcat_h,
            p.weights,
            p.kq,
            p.kr,
            p.law,
        )
        r["dose_h"] = r["time_h"] - dose_at
        r["sum_exchange_u_h"] = sum(rates)
        r["Asn_exchange_u_h"] = rates[1]
        r["rna_load_u"] = sum(x * w for x, w in zip(free, p.weights, strict=True))
        r["Asn_weighted_u"] = free[1] * p.weights[1]
        for gene in GENES:
            r[gene + "_total_u"] = r[gene + "_chains"] / context.copies_per_u
    return rows


def slim(rows, **label):
    keys = FIELDS + ["Asn_exchange_u_h", "rna_load_u", "Asn_weighted_u"]
    for g in GENES:
        keys += [f"{g}_{k}" for k in [*GENE_FIELDS, "total_u", *NUCLEAR]]
    for row in rows:
        yield dict(**label, dose_h=row["dose_h"], **{k: row.get(k) for k in keys})


def series(rows, key):
    return np.array([r[key] for r in rows], dtype=float)


def absmax(values):
    return float(np.max(np.abs(values)))


def at(rows, h):
    return next(row for row in rows if abs(row["dose_h"] - h) < 1e-9)


def rising(t, y, target=0.0):
    """First observed or linearly bracketed crossing. No extrapolation."""
    hits = np.flatnonzero(y >= target)
    if not len(hits):
        return None
    j = hits[0]
    if not j:
        return float(t[0])
    f = (target - y[j - 1]) / (y[j] - y[j - 1])
    return float(t[j - 1] + (t[j] - t[j - 1]) * f)


def balances(trace, rows, **label):
    """Partition identities plus independent quadrature from sampled fluxes.

    Each interval has continuous conditions. Integration discrepancies here
    depend on the sample spacing as well as the ODE solver tolerance.
    """
    cell, t = trace.cell, trace.times
    scale = cell.context.copies_per_u
    v = lambda key: series(rows, key)
    mu = v("growth_h")
    tgt = v("tgt_u")
    result = dict(**label, samples=len(t))

    def drift(stock, flow):
        return absmax(stock - stock[0] - cumulative_trapezoid(flow, t, initial=0))

    for i, g in enumerate(GENES):
        total = v(g + "_total_u")
        immature = v("immature_qtrt1_u") if not i else np.zeros_like(t)
        free = v("free_" + g.lower() + "_u")
        inactive = v("inaccessible_" + g.lower() + "_u")
        exit_h = cell.program.intrinsic[cell.indices[g]] + mu
        birth = v(g + "_chains_h") / scale
        ready = v(g + "_ready_u_h")
        result[g + "_partition_u"] = absmax(total - immature - free - inactive - tgt)
        result[g + "_min_free_u"] = free.min()
        result[g + "_negative_samples"] = int((free < 0).sum())
        reconstructed = free_chains(cell, g, t, v)
        negative = np.flatnonzero(free < 0)
        result[g + "_first_negative_h"] = t[negative[0]] if len(negative) else None
        result[g + "_free_replay_at_min_u"] = reconstructed[np.argmin(free)]
        result[g + "_min_replayed_free_u"] = reconstructed.min()
        result[g + "_free_quadrature_u"] = absmax(free - reconstructed)
        result[g + "_min_free_at_h"] = t[np.argmin(free)]
        result[g + "_min_ribosomes"] = v(g + "_ribosomes").min()
        result[g + "_total_quadrature_u"] = drift(total, birth - exit_h * total)
        result[g + "_mature_quadrature_u"] = drift(
            total - immature, ready - exit_h * (total - immature)
        )
        result[g + "_arrival_quadrature_copies"] = drift(
            v(g + "_mrna"),
            v(g + "_mrna_synthesis_h") - v(g + "_mrna_degradation_h") - mu * v(g + "_mrna"),
        )
        if cell.transit_slice is not None:
            net = v(g + "_recruited_h") - v(g + "_transit_dilution_h") - v(g + "_mrna_synthesis_h")
            result[g + "_transit_residual_h"] = absmax(v(g + "_transit_change_h") - net)
            result[g + "_transit_quadrature_copies"] = drift(v(g + "_in_flight"), net)
            result[g + "_min_transit_copies"] = min(
                v(f"{g}_{name}_copies").min() for name in cell.config.qtrt_rna.stages
            )
        else:
            result[g + "_transit_residual_h"] = None
            result[g + "_transit_quadrature_copies"] = None
            result[g + "_min_transit_copies"] = None

    result.update(
        min_immature_u=v("immature_qtrt1_u").min(),
        direct_QTRT2_difference_u_h=absmax(v("QTRT2_chains_h") / scale - v("QTRT2_ready_u_h")),
        tgt_quadrature_u=drift(tgt, v("tgt_pairing_u_h") - v("tgt_loss_u_h")),
        summed_exchange_difference_u_h=absmax(v("exchange_u_h") - v("sum_exchange_u_h")),
        guanine_quadrature_pmol=drift(v("released_guanine_pmol"), v("exchange_pmol_h")),
    )
    for key in (
        "well_error_pmol",
        "protein_error_pg",
        "ribosome_error",
        "energy_error_fmol",
        "translation_error_fmol",
        "carbon_error_pmol",
        "population_error",
    ):
        result[key] = absmax(v(key))
    return result


def pct(value, ref):
    return 100.0 * (value / ref - 1.0)


def pulse_summary(rows, intact, **label):
    start, stop, same = rows[0], rows[-1], intact[-1]
    c = "formed_residues"
    return dict(
        **label,
        initial_tgt_u=start["tgt_u"],
        initial_immature_u=start["immature_qtrt1_u"],
        initial_engaged=start["engaged_ribosomes"],
        initial_ribosomes=start["ribosomes"],
        initial_protein_pg=start["protein_pg"],
        tgt4_u=at(rows, 4)["tgt_u"],
        tgt8_u=at(rows, 8)["tgt_u"],
        tgt16_u=stop["tgt_u"],
        active16_u=stop["catalytic_tgt_u"],
        Asn3=at(rows, 3)["fraction_Asn"],
        Asn4=at(rows, 4)["fraction_Asn"],
        Asn8=at(rows, 8)["fraction_Asn"],
        Asn16=stop["fraction_Asn"],
        Asn_half_h=rising(series(rows, "time_h"), series(rows, "fraction_Asn"), 0.5),
        q4_uM=at(rows, 4)["q_uM"],
        exchange4_u_h=at(rows, 4)["exchange_u_h"],
        guanine16_pmol=stop["released_guanine_pmol"],
        residues16=stop[c],
        residues_change_pct=pct(stop[c], same[c]),
        atp16_fmol=stop["translation_atp_fmol"],
        atp_change_pct=pct(stop["translation_atp_fmol"], same["translation_atp_fmol"]),
        cells16=stop["cells"],
        cells_change_pct=pct(stop["cells"], same["cells"]),
        QTRT1_completion_at_1min_h=at(rows, 1 / 60)["QTRT1_chains_h"],
        QTRT2_completion_at_1min_h=at(rows, 1 / 60)["QTRT2_chains_h"],
        QTRT1_completion_at_1h_h=at(rows, 1)["QTRT1_chains_h"],
        QTRT2_completion_at_1h_h=at(rows, 1)["QTRT2_chains_h"],
    )


def recovery_summary(variant, gate, gene, sham, hold, resume):
    """Separate the induced response from the simultaneous loss in the hold arm."""
    t = series(resume, "dose_h")
    if any(not np.array_equal(t, series(v, "dose_h")) for v in (sham, hold)):
        raise ValueError("Mismatched intervention grids")

    def response(key, fraction=0.5):
        def measure(arm):
            if key == "mature":
                amount = series(arm, gene + "_total_u")
                if gene == "QTRT1":
                    amount -= series(arm, "immature_qtrt1_u")
                return amount
            return series(arm, key)

        r, h, s = (measure(arm) for arm in (resume, hold, sham))
        # A vanishing contrast does not define a half-response.
        if np.min(s - h) <= 0:
            return None
        return rising(t, (r - h) / (s - h), fraction)

    def minutes(hours):
        return 60 * hours if hours is not None else None

    def delay(t1, t0):
        return t1 - t0 if t1 is not None and t0 is not None else None

    turn = rising(t, series(resume, "tgt_pairing_u_h") - series(resume, "tgt_loss_u_h"))
    complete = response(gene + "_chains_h")
    ready = response(gene + "_ready_u_h")
    assembled = response("tgt_u")
    restoration = resume[0]
    # Time to recover half of the initial absolute shortfall from the sham
    # provides a second definition that does not use a decaying hold arm.
    shortfall = series(sham, "tgt_u") - series(resume, "tgt_u")
    closure = rising(t, shortfall[0] / 2 - shortfall)
    out = dict(
        variant=variant,
        gate=gate,
        gene=gene,
        block_h=restoration["time_h"],
        cells_at_dose=restoration["cells"],
        fraction_chains_at_dose=restoration[gene + "_chains"] / sham[0][gene + "_chains"],
        fraction_mrna_at_dose=restoration[gene + "_mrna"] / sham[0][gene + "_mrna"],
        tgt_at_dose_u=restoration["tgt_u"],
        sham_at_dose_u=sham[0]["tgt_u"],
        Asn_at_dose=restoration["fraction_Asn"],
        mrna_arrival50_min=minutes(response(gene + "_mrna_synthesis_h"))
        if gate == "transcription"
        else None,
        mrna50_h=response(gene + "_mrna") if gate == "transcription" else None,
        completion50_min=minutes(complete),
        delivery50_min=minutes(ready),
        completion_to_delivery_min=minutes(delay(ready, complete)),
        total_chain50_h=response(gene + "_total_u"),
        mature_chain50_h=response("mature"),
        tgt_turn_h=turn,
        tgt_min_u=min(series(resume, "tgt_u")),
        tgt10_h=response("tgt_u", 0.1),
        tgt50_h=assembled,
        completion_to_tgt50_h=delay(assembled, complete),
        half_initial_deficit_h=closure,
        resume_Asn50_h=rising(t, series(resume, "fraction_Asn"), 0.5),
        hold_Asn50_h=rising(t, series(hold, "fraction_Asn"), 0.5),
        sham_Asn50_h=rising(t, series(sham, "fraction_Asn"), 0.5),
    )
    for arm, rows in (("resume", resume), ("hold", hold), ("sham", sham)):
        out[arm + "_Asn4"] = at(rows, 4)["fraction_Asn"]
        out[arm + "_Asn8"] = at(rows, 8)["fraction_Asn"]
        out[arm + "_tgt4_u"] = at(rows, 4)["tgt_u"]
        out[arm + "_tgt8_u"] = at(rows, 8)["tgt_u"]
        out[arm + "_tgt16_u"] = at(rows, 16)["tgt_u"]
        out[arm + "_tgt72_u"] = rows[-1]["tgt_u"]
        out[arm + "_aa16"] = at(rows, 16)["formed_residues"] - rows[0]["formed_residues"]
    # Distinguish early enzyme recovery from a late substrate ceiling.
    for k, crossing in (("tgt50", assembled), ("tgt_turn", turn)):
        out["resume_Asn_at_" + k] = (
            np.interp(crossing, t, series(resume, "fraction_Asn")) if crossing is not None else None
        )
    out["aa16_resume_vs_hold_pct"] = pct(out["resume_aa16"], out["hold_aa16"])
    out["aa16_resume_vs_sham_pct"] = pct(out["resume_aa16"], out["sham_aa16"])
    return out


def capacity(cell, rows, label):
    """Apply the analytical Zhang 3–4 h bound in ../tools/q_jump.py.

    The best-case trajectory starts at the observed fraction. The
    ordinary integrated trajectory is reported separately.
    """
    from scipy.optimize import brentq
    from ..qdata import DOSES, TIMES, assays

    p = cell.profile.pulse
    if p.law != "product":
        raise ValueError("Bound requires independent saturation")
    observed = assays().measured[DOSES.index(10), SPECIES.index("Asn")]
    f, end = (float(observed[list(TIMES).index(t)]) for t in (3, 4))
    T, K = p.pools[1], p.kr / p.weights[1]

    def needed(goal):
        return T * (goal - f) + K * log((1 - f) / (1 - goal))

    sample = [r for r in rows if 3 <= r["dose_h"] <= 4]
    t = series(sample, "dose_h")
    live = series(sample, "catalytic_tgt_u")
    paired_limit = (
        np.minimum(
            series(sample, "QTRT1_total_u") - series(sample, "immature_qtrt1_u"),
            series(sample, "QTRT2_total_u"),
        )
        * cell.context.accessible_tgt
    )
    result = dict(
        variant=label,
        observed3=f,
        observed4=end,
        simulated3=sample[0]["fraction_Asn"],
        simulated4=sample[-1]["fraction_Asn"],
        required_u=needed(end),
        actual_Asn_exchange_u=trapezoid(series(sample, "Asn_exchange_u_h"), t),
    )
    for name, amount in (("active", live), ("all_eligible", paired_limit)):
        budget = trapezoid(p.kcat_h * amount, t)
        result[name + "_capacity_u"] = budget
        result[name + "_ceiling"] = brentq(lambda x: needed(x) - budget, f, 1 - 1e-12)
    return result


def contribution(cell, ref, model, label):
    """Exact factors in the instantaneous Asn exchange ratio, fixed kcat and Km.

    For the product law, v_Asn = kcat E q/(Kq+q) wA G_A/(Kr+sum wj Gj).
    The four ratios multiply to v_model/v_reference. Their logarithms add.
    These conditional comparisons do not intervene on the substrate pools.
    """
    p = cell.profile.pulse
    if p.law != "product":
        raise ValueError("Factorization requires independent saturation")
    for t in (0.5, 1, 2, 3, 4, 6, 8, 16):
        a, b = at(ref, t), at(model, t)
        speed = b["Asn_exchange_u_h"] / a["Asn_exchange_u_h"]
        factors = dict(
            enzyme=b["tgt_u"] / a["tgt_u"],
            q_saturation=(b["q_uM"] / (p.kq + b["q_uM"])) / (a["q_uM"] / (p.kq + a["q_uM"])),
            unmodified_Asn=b["Asn_weighted_u"] / a["Asn_weighted_u"],
            shared_denominator=(p.kr + a["rna_load_u"]) / (p.kr + b["rna_load_u"]),
        )
        derivative_h = (
            cell.context.pairing * (b["free_qtrt1_u"] + b["free_qtrt2_u"])
            + cell.tgt_loss
            + b["growth_h"]
        )
        yield dict(
            variant=label,
            time_h=t,
            **factors,
            Asn_exchange_ratio=speed,
            factor_residual=speed - np.prod(list(factors.values())),
            local_pairing_relaxation_h=1 / derivative_h,
            QTRT1_mature_versus_QTRT2_u=b["QTRT1_total_u"]
            - b["immature_qtrt1_u"]
            - b["QTRT2_total_u"],
            q_saturation_fraction=b["q_uM"] / (p.kq + b["q_uM"]),
            q_change_uM=b["q_uM"] - a["q_uM"],
        )
