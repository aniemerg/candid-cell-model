"""Measured conditions kept separate from the feed-switch controls.

No culture equation reads an observation. Supply the initial recipe and
pulse times only, then compare the resulting rates with published data.
"""

import csv
import json
from dataclasses import asdict, replace

import numpy as np

from runs.hela.cell import POS, Condition
from runs.hela_gem.adapter import LEDGER, Adapter, shared_cell
from runs.hela_gem.culture import Culture, advance
from runs.hela_gem.genome_input import SUPPLEMENTS
from runs.hela_gem.material import medium
from runs.hela_gem.network import EXT, J
from runs.hela_gem.observe import measure
from runs.hela_gem.report import coarse, write_csv, write_json
from runs.hela_gem.supply import HALF
from runs.hela_gem.units import AA, DATA, L

MET = AA.index("M")
# Bruhat et al., JBC 1997 Fig 3A, doi:10.1074/jbc.272.28.17588.
# Doses and pulse timing are inputs. Read observed incorporation after
# all dose calculations. Complete medium/cell density were unspecified.
DOSES_UM = (420, 140, 70, 35, 0)
PULSE = (13.0, 16.0)
F12 = Condition(glucose_mM=17.50556, glutamine_mM=2.5, pyruvate_mM=0.5)
# Soma et al., doi:10.3390/metabo12090807 Figs 5–6. Untreated means
# are approximate readings. No use of final cell counts as a boundary.
SOMA_NAMES = (
    "Ala",
    "Arg",
    "Asn",
    "Asp",
    "Cystine as plotted",
    "Gln",
    "Glu",
    "Gly",
    "His",
    "Ile",
    "Leu",
    "Lys",
    "Met",
    "Phe",
    "Pro",
    "Ser",
    "Thr",
    "Trp",
    "Tyr",
    "Val",
    "Glucose",
    "Lactate",
)
SOMA = dict(
    zip(
        SOMA_NAMES,
        (
            "A",
            "R",
            "N",
            "D",
            "CySS",
            "Q",
            "E",
            "G",
            "H",
            "I",
            "L",
            "K",
            "M",
            "F",
            "P",
            "S",
            "T",
            "W",
            "Y",
            "V",
            "Glucose",
            "Lactate",
        ),
        strict=True,
    )
)


def pulse(a, segment):
    """Incorporated methionine, integrated over the living population.

    Primary endpoint is total new Met in the pulse. A passive tracer
    sensitivity assumes immediate mixing in the same free pool. Unit
    specific activity outside and unlabelled recycled methionine give
    df/dt=(in*(1-f)-recovered*f)/pool. This ignores labeled re-release,
    tRNA delays, tracer depletion, protein disposal and channeling.
    """
    rows = [s for s in segment.samples if PULSE[0] <= s.time_h <= PULSE[1]]
    x0, x1 = rows[0].state, rows[-1].state
    n = a.cell.well.initial_cells
    met = (x1 - x0)[a.y.made][MET]
    residence = n * (x1 - x0)[POS["cell_hours"]]
    # Two paired passive calculations. The first admits only net influx.
    # The second allows isotope self-exchange without adding any material
    # to the cell. Lin & Winchell, JCI 1970 Table I, dog marrow at 50 µM
    # Met: free-pool efflux 0.13/min (doi:10.1172/JCI106288). Borrow
    # the coefficient. Cap by the uncommitted heterodimer capacity and
    # current outside Met. Trans-stimulation in human WI38 fibroblasts
    # (PMID 638147) supports exchange, but neither identifies HeLa rates
    # nor the carrier-specific attribution. No net energy from exchange.
    labeled, fraction = np.zeros(2), np.zeros(2)
    exchanged = 0.0

    def rates(sample):
        r = a.cell.rhs(sample.time_h, sample.state, sample.inputs, expose=True).allocation
        outside = r.boundary.medium_mm[EXT["M"]]
        spare = r.result.spare_lat * outside / (outside + HALF["LAT"])
        amount = max(0.0, r.boundary.pools[MET])
        swap = min(spare, 0.13 * 60 * amount)
        return np.array(
            [
                r.result.exchange[EXT["M"]],
                r.boundary.request.returned[MET] + max(0.0, r.result.paths[J["whole_aa_M"]]),
                amount,
                swap,
                r.boundary.cells,
            ]
        )

    old = rates(rows[0])
    for left, right in zip(rows[:-1], rows[1:], strict=True):
        new = rates(right)
        incoming, recovered, amount, swap, cells = 0.5 * (old + new)
        old = new
        dt = right.time_h - left.time_h
        exchanged += swap * dt * cells / 1000.0
        # Analytic labeling within each minute, times the actual gross
        # incorporation integral. Paired rates q inward and q outward
        # appear as q*(1-f) in the label equation, zero in the stock.
        gross = np.array([incoming, incoming + swap])
        total = gross + recovered
        average = fraction.copy()
        if amount > 0:
            active = total > 0
            step = dt * total[active] / amount
            target = gross[active] / total[active]
            offset = fraction[active] - target
            average[active] = target + offset * (-np.expm1(-step) / step)
            fraction[active] = target + offset * np.exp(-step)
        labeled += average * (right.state - left.state)[a.y.made][MET]
    # Independent resource calculation over exactly the pulse, including
    # entry stocks and extensive amounts at the actual living population.
    # Neither the observed bar height nor the control enters this step.
    y, dx = a.y, x1 - x0
    live0, live1 = (
        n * x0[POS["population"]] / 1000.0,
        n * x1[POS["population"]] / 1000.0,
    )
    pending0 = x0[y.waiting][L] * live0
    free0, free1 = a.free(x0)[L] * live0, a.free(x1)[L] * live1
    uptake = a.net.external[EXT["L"]] @ dx[y.paths]
    # Additional net contribution from full Human-GEM, including
    # serum protein hydrolysis. Do not count the latter twice.
    other = a.net.nonprotein[L] @ dx[y.paths] - uptake
    retired = dx[y.lost][L]
    liberated = retired - dx[y.committed][L] + dx[y.cleared][L]
    returned = a.policy.recycling * liberated
    incorporated = dx[y.made][L]
    leu = dict(
        L_free_start_pmol=free0,
        L_free_end_pmol=free1,
        L_pending_start_pmol=pending0,
        L_net_uptake_pmol=uptake,
        L_other_net_pmol=other,
        L_albumin_released_pmol=64 * dx[y.paths][J["whole_albumin_digest"]],
        L_extra_turnover_pmol=dx[y.ledger][LEDGER.index("induced_leucine_pmol")],
        L_retired_pmol=retired,
        L_liberated_pmol=liberated,
        L_recovered_pmol=returned,
        L_incorporated_pmol=incorporated,
        L_removed_free_pmol=dx[y.removed][L],
        L_balance_error_pmol=free0
        + uptake
        + other
        + returned
        - incorporated
        - dx[y.removed][L]
        - free1,
    )
    return dict(
        **leu,
        met_pmol=met,
        live_cell_hours=residence,
        met_fmol_cell_h=1000 * met / residence,
        pulse_weighted_pmol=labeled[0],
        end_relative_specific_activity=fraction[0],
        swap_weighted_pmol=labeled[1],
        end_mixed_specific_activity=fraction[1],
        matched_in_and_out_pmol=exchanged,
    )


def leucine(out, *, policy, interval, rtol, report):
    """Reserved endpoint, with the same initial live cultures for all doses."""
    a = Adapter(shared_cell(), policy)
    predictions = []
    # The old model has no L input. One identical trajectory is sufficient
    # for the normalized comparator including its own change in cell count.
    control = coarse(a.cell, F12, [PULSE[1]], rtol=rtol)
    write_csv(out / "bruhat_coarse.csv", (q for q in control if q["time_h"] in (0, *PULSE)))
    for dose in DOSES_UM:
        report(f"Bruhat {dose:g} µM leucine, 16 h")
        c = Culture.start(a, condition=F12, bath=medium("f12", L=dose / 1000.0))
        segment = advance(
            a,
            c,
            PULSE[1],
            interval=interval,
            rtol=rtol,
            include=np.linspace(*PULSE, 181),
        )
        z, _, _ = measure(a, segment.samples[-1])
        predictions.append(
            dict(
                dose_uM=dose,
                **pulse(a, segment),
                live_16h=z["cells"],
                leucine_16h_uM=1000 * z["leucine_mM"],
                translation_16h_aa_s=z["translation_aa_s"],
                glucose_16h_mM=z["glucose_mM"],
                glutamine_16h_mM=z["glutamine_mM"],
                lactate_16h_mM=z["medium_lactate_mM"],
                integrated_aa_pmol=z["incorporated_pmol"],
            )
        )
    reference = predictions[0]
    source = json.loads((DATA / "holdout/bruhat1997_leucine_translation.json").read_text())
    obs = {z["leucine_um"]: z for z in source["observations"]}
    for row in predictions:
        datum = obs[row["dose_uM"]]
        row.update(
            well_pct=100 * row["met_pmol"] / reference["met_pmol"],
            coarse_pct=100.0,
            per_live_pct=100 * row["met_fmol_cell_h"] / reference["met_fmol_cell_h"],
            tracer_pct=100 * row["pulse_weighted_pmol"] / reference["pulse_weighted_pmol"],
            exchange_pct=100 * row["swap_weighted_pmol"] / reference["swap_weighted_pmol"],
            observed_pct=datum["value"],
            upper_cap_pp=datum["upper_errorbar_size"],
        )
        row.update(
            gem_error_pp=row["well_pct"] - datum["value"],
            coarse_error_pp=100.0 - datum["value"],
        )
    # Diagnostic conditional on this simulated history, composition and
    # tracer interpretation. This is not an upper bound on a different
    # culture with changed survival, turnover, exposure or labeling.
    budget = []
    for r in predictions:
        delivered = r["L_free_start_pmol"] + r["L_net_uptake_pmol"] + r["L_other_net_pmol"]
        regular = delivered + r["L_liberated_pmol"]
        extreme = delivered + r["L_pending_start_pmol"] + r["L_retired_pmol"]
        contrast = r["L_incorporated_pmol"] / r["met_pmol"] * reference["met_pmol"] / 100
        implied = contrast * r["observed_pct"]
        budget.append(
            dict(
                dose_uM=r["dose_uM"],
                **{k: v for k, v in r.items() if k.startswith("L_")},
                predicted_pct=r["well_pct"],
                observed_pct=r["observed_pct"],
                L_implied_pmol=implied,
                all_liberated_ceiling_pct=regular / contrast,
                instant_processing_ceiling_pct=extreme / contrast,
                excess_over_extreme_pmol=max(0.0, implied - extreme),
            )
        )
    write_csv(out / "bruhat_budget.csv", budget)
    write_csv(out / "bruhat.csv", predictions)

    def scores(field, use_text=False):
        errors = [
            r[field] - (60.0 if use_text and r["dose_uM"] == 0 else r["observed_pct"])
            for r in predictions[1:]
        ]
        return dict(
            mae_pp=np.mean(np.abs(errors)),
            bias_pp=np.mean(errors),
            rmse_pp=np.sqrt(np.mean(np.square(errors))),
        )

    summary = dict(
        source=source["dataset_id"],
        interval_h=interval,
        rtol=rtol,
        policy=asdict(policy),
        pulse_h=PULSE,
        assumptions=asdict(F12),
        cells=a.cell.well.initial_cells,
        volume_ml=a.cell.well.medium_ml,
        n_contrasts=len(predictions) - 1,
        primary="Met incorporated over all living cells during pulse, % of 420 µM. No parameter fit.",
        leucine_budget="Fixed realized history and Leu/Met mixture over hours 13–16. The first ceiling spends free Leu, uptake, net full-network supply including albumin and all modeled liberation. The second also clears all pending material immediately and recovers all newly retired Leu. Both ignore mortality losses and leave zero free stock. Extra endogenous turnover is already part of retirement.",
        comparator="Unchanged host. No leucine input, so exactly 100% at every dose.",
        descriptive="Four contrasts share a denominator. No precision weighting or inference.",
        gem=scores("well_pct"),
        coarse=scores("coarse_pct"),
        rounded_text_gem=scores("well_pct", True),
        rounded_text_coarse=scores("coarse_pct", True),
        per_live_sensitivity=scores("per_live_pct"),
        net_only_sensitivity=scores("tracer_pct"),
        exchange_sensitivity=scores("exchange_pct"),
        caveat="Balanced exchange is an exploratory assay interpretation after the first score.",
    )
    write_json(out / "bruhat_score.json", summary)
    return summary


def serum(out, *, policy, interval, rtol, report):
    """Can protein carried by retained fluid cover the pulse shortfall?

    Each transfer hypothesis has its own fed comparator. This experiment
    never supplies the measured incorporation or an inferred missing pool.
    """
    variants = {
        "no_capture": replace(policy, albumin_capture=0.0),
        "working": policy,
        # Pelchen-Matthews et al., J Exp Med Table 2, CD4-expressing
        # HeLa. Optimistic capture and faster processing are assumptions.
        "high_delivery": replace(
            policy, fluid_pl_h=0.02958, albumin_capture=1.0, albumin_half_h=0.25
        ),
    }
    rows = []
    for name, settings in variants.items():
        a = Adapter(shared_cell(), settings)
        reference = None
        for dose in (420.0, 0.0):
            report(f"Serum albumin {name}, {dose:g} µM free leucine")
            recipe = medium("f12", L=dose / 1000.0)
            initial = Culture.start(a, condition=F12, bath=recipe)
            seg = advance(
                a,
                initial,
                PULSE[1],
                interval=interval,
                rtol=rtol,
                include=np.linspace(*PULSE, 181),
            )
            exposure = pulse(a, seg)
            if reference is None:
                reference = exposure["met_pmol"]
            last, error, _ = measure(a, seg.samples[-1])
            rows.append(
                dict(
                    assumption=name,
                    dose_uM=dose,
                    initial_albumin_uM=1000 * recipe[EXT["albumin"]],
                    fluid_fL_h=1000 * settings.fluid_pl_h,
                    captured=settings.albumin_capture,
                    digestion_half_h=settings.albumin_half_h,
                    lysosome_fmol=last["lysosomal_albumin_fmol"],
                    entry_pmol=last["albumin_entry_pmol"],
                    digested_pmol=last["albumin_digested_pmol"],
                    albumin_balance_error_pmol=error["lysosomal_albumin_error_pmol"],
                    pulse_relative_pct=100 * exposure["met_pmol"] / reference,
                    pulse_Met_pmol=exposure["met_pmol"],
                    pulse_leucine_from_albumin_fmol_h=1000
                    * exposure["L_albumin_released_pmol"]
                    / exposure["live_cell_hours"],
                    **{k: v for k, v in exposure.items() if k.startswith("L_")},
                )
            )
        write_csv(out / "serum_albumin.csv", rows)


def exchange(out, *, policy, interval, rtol, report):
    """Separate comparison of untreated extracellular changes over 48 h."""
    with (DATA / "transport_data/soma2022_hela_exchange_endpoints.csv").open() as f:
        source = list(csv.DictReader(f))
    initial = {SOMA[r["species"]]: float(r["untreated_0h_uM_approx"]) / 1000 for r in source}
    cond = Condition(
        glucose_mM=initial["Glucose"],
        glutamine_mM=initial["Q"],
        lactate_mM=initial["Lactate"],
    )
    bath = medium(**{k: v for k, v in initial.items() if k in EXT})
    # Initial count from methods. The medium volume and repeated sampling
    # are unresolved, transfer the example volume and assume a closed batch.
    a = Adapter(shared_cell(100000.0, 5 / 3), policy)
    report("Soma untreated initial medium, 48 h")
    start = Culture.start(a, condition=cond, bath=bath)
    seg = advance(a, start, 48.0, interval=interval, rtol=rtol)
    z, _, ledger = measure(a, seg.samples[-1])
    coarse_end = coarse(a.cell, cond, [48.0], rtol=rtol)[-1]
    keys = dict(Glucose="glucose_mM", Q="glutamine_mM", Lactate="medium_lactate_mM")
    predicted = {r["amino_acid"]: r["medium_mM"] for r in ledger}
    predicted.update({k: z[key] for k, key in keys.items()})
    # Development comparison. Try weaker human LAT counter-substrates
    # with one common heterodimer budget, and no fitted exchange rate.
    alt_policy = replace(policy, selection="spare_gln", additional_donors=True)
    previous = Adapter(a.cell, replace(policy, asct_activity=0.0))
    report("Soma untreated, prior boundary without net ASCT2 exchange")
    prior = advance(
        previous,
        Culture.start(previous, condition=cond, bath=bath),
        48.0,
        interval=interval,
        rtol=rtol,
    )
    earlier, _, ledger0 = measure(previous, prior.samples[-1])
    no_exchange = {r["amino_acid"]: r["medium_mM"] for r in ledger0}
    no_exchange.update({k: earlier[key] for k, key in keys.items()})
    bg = initial["Glucose"] - no_exchange["Glucose"]
    alternative = Adapter(a.cell, alt_policy)
    report("Soma untreated, alternative donors and glutamine-sparing selection")
    seg2 = advance(
        alternative,
        Culture.start(alternative, condition=cond, bath=bath),
        48.0,
        interval=interval,
        rtol=rtol,
    )
    z2, _, ledger2 = measure(alternative, seg2.samples[-1])
    other = {r["amino_acid"]: r["medium_mM"] for r in ledger2}
    other.update({k: z2[key] for k, key in keys.items()})
    ag = initial["Glucose"] - other["Glucose"]
    observed = {SOMA[r["species"]]: float(r["untreated_48h_uM_approx"]) / 1000 for r in source}
    pg = initial["Glucose"] - predicted["Glucose"]
    og = initial["Glucose"] - observed["Glucose"]
    cg = initial["Glucose"] - coarse_end[keys["Glucose"]]
    rows = []
    for k, original in initial.items():
        expected, actual = original - observed[k], original - predicted[k]
        row = dict(
            species=k,
            initial_mM=original,
            approximate_48h_mM=observed[k],
            conditional_48h_mM=predicted[k],
            observed_net_in_mM=expected,
            predicted_net_in_mM=actual,
            observed_mol_per_mol_glucose=expected / og,
            predicted_mol_per_mol_glucose=actual / pg,
            alternative_48h_mM=other[k],
            alternative_mol_per_mol_glucose=(original - other[k]) / ag,
            no_ASCT2_mol_per_mol_glucose=(original - no_exchange[k]) / bg,
        )
        if k in keys:
            row.update(
                coarse_48h_mM=coarse_end[keys[k]],
                coarse_mol_per_mol_glucose=(original - coarse_end[keys[k]]) / cg,
            )
        rows.append(row)
    write_csv(out / "soma_exchange.csv", rows)
    write_json(
        out / "soma_conditions.json",
        dict(
            source="Soma et al. 2022 Figures 5B, 6. Approximate readings, development comparison.",
            limitation="Unknown effective volume and sample replacement. Use signs and ratios.",
            conditions=asdict(cond),
            bath_mM=dict(zip(EXT, bath, strict=True)),
            policy=asdict(policy),
            cells=a.cell.well.initial_cells,
            volume_ml=a.cell.well.medium_ml,
            no_ASCT2_cells_48h=earlier["cells"],
            alternative_policy=asdict(alt_policy),
            alternative_cells_48h=z2["cells"],
            cells_48h=z["cells"],
            coarse_cells_48h=coarse_end["cells"],
            interval_h=interval,
            rtol=rtol,
        ),
    )


# Pawlowski & Vaughan, J Cell Biol 1972, Fig 1 and Methods,
# https://doi.org/10.1083/jcb.52.2.409 . HeLa S3 suspension in Eagle's
# medium + 5% calf serum. Approximate with suspension MEM, Gibco 11380
# https://www.thermofisher.com/us/en/home/technical-resources/media-formulation.105.html
# plus assumed 2 mM Gln. Scale the serum proxies from 10% to 5%.
# The 4 mM chase at 200x and the 1/20 labeling condition imply 20 uM
# Leu at labeling and 0.4 mM during normal growth. Use the former only
# during the pulse in the main comparison. Serum additions unresolved.
EAGLE = dict(
    R=0.5971564,
    CySS=0.09904154,
    H=0.2,
    I=0.39694658,
    L=0.4,
    K=0.3989071,
    M=0.10067114,
    F=0.19393939,
    T=0.40336135,
    W=0.04901961,
    Y=0.23111111,
    V=0.3931624,
    Cho=0.007142857,
    FA=0.05,
    albumin=0.0186,
    sterol=0.00375,
)
LABEL_H = 0.5
HARVEST = (0.0, 6.0, 12.0, 20.0)


def valine(out, *, policy, interval, rtol, report):
    """An additional experimental comparison in suspension. No model fit.

    Each aliquot starts from its own accepted prelabel state. A fresh
    labeling bath is an assumption. Restore all listed nutrients except
    the experimental V level and low L. Preserve the historical living
    count to avoid imposing an observed future count. Compare uptake-
    independent gross Leu incorporation per live-cell hour. The specific
    activity of intracellular leucine was not measured here.
    """
    cond = Condition(glucose_mM=5.5555553, glutamine_mM=2.0)
    a = Adapter(shared_cell(600000.0, 1.0), policy)
    base = dict.fromkeys((k for k in EXT if k not in SUPPLEMENTS), 0.0)
    base.update(EAGLE)
    opts = dict(interval=interval, rtol=rtol)
    rows = []
    for name, val in (("complete", base["V"]), ("no_valine", 0.0)):
        report(f"Pawlowski and Vaughan, {name}, four 30 min Leu pulses")
        bath = medium(**{**base, "V": val})
        label = medium(**{**base, "L": 0.020, "V": val})
        bulk = Culture.start(a, condition=cond, bath=bath)
        for t in HARVEST:
            if t:
                bulk = advance(a, bulk, t, **opts).end
            sample = bulk.renew(a, label)
            pulse_run = advance(a, sample, t + LABEL_H, **opts)
            change = pulse_run.end.state - bulk.state
            rate = (
                1000 * change[a.y.made][L] / (a.cell.well.initial_cells * change[POS["cell_hours"]])
            )
            before = bulk.feed.bath(bulk.state, a.y, a.net, a.cell.well.medium_ml)
            r, check, _ = measure(a, pulse_run.samples[-1])
            rows.append(
                dict(
                    condition=name,
                    prelabel_h=t,
                    pulse_h=LABEL_H,
                    live_at_pulse=bulk.state[POS["population"]] * a.cell.well.initial_cells,
                    leucine_before_mM=before[EXT["L"]],
                    valine_before_mM=before[EXT["V"]],
                    glucose_before_mM=cond.glucose_mM - bulk.state[POS["glucose_net_pmol"]] / 1.0e6,
                    leucine_end_mM=r["leucine_mM"],
                    leucine_incorporated_pmol=change[a.y.made][L],
                    leucine_fmol_cell_h=rate,
                    translation_end_aa_s=r["translation_aa_s"],
                    residue_error_pmol=check["residue_error_pmol"],
                    min_precursor_fmol=check["min_precursor_fmol"],
                    min_medium_mM=check["min_medium_mM"],
                    min_free_aa_fmol=check["min_free_aa_fmol"],
                    active_constraints=r["active_constraints"],
                )
            )
    control = {
        r["prelabel_h"]: r["leucine_fmol_cell_h"] for r in rows if r["condition"] == "complete"
    }
    # The text quantifies 6 h and approximates 20 h. Leave 12 h blank.
    observed = {6.0: 22.0, 20.0: 18.0}
    for r in rows:
        t = r["prelabel_h"]
        r.update(
            pct_of_growing=100 * r["leucine_fmol_cell_h"] / control[0.0],
            pct_of_time_matched=100 * r["leucine_fmol_cell_h"] / control[t],
            coarse_time_matched_pct=100.0,
            paper_pct_of_growing=observed.get(t) if r["condition"] == "no_valine" else None,
        )
    write_csv(out / "pawlowski_valine.csv", rows)
    write_json(
        out / "pawlowski_conditions.json",
        dict(
            source="Pawlowski & Vaughan 1972, Fig 1. https://doi.org/10.1083/jcb.52.2.409",
            scope="Additional comparison after development. No parameter fit. No 50S subunit prediction.",
            uncertainty="Recipe proxy, serum, suspension, gas transfer and pulse medium replacement.",
            endpoint="Total productive leucine incorporation per live cell-hour, equal specific activity assumed.",
            denominators="Growing aliquot at 0 h and a second, time-matched fed control. Coarse lacks V.",
            inputs=asdict(cond),
            proxy_mM=base,
            pulse_leucine_mM=0.020,
            pulse_h=LABEL_H,
            initial_cells=a.cell.well.initial_cells,
            volume_ml=a.cell.well.medium_ml,
            policy=asdict(policy),
            **opts,
        ),
    )
