"""Generate HeLa translation capacity and retrospective runoff comparisons.

Seedhom et al., eLife doi:10.7554/eLife.89015, Fig. 2B and 6C/F.
Fig. 2B is a representative trace, already inspected. Scores and any grid
selection are retrospective. No absolute bulk flux is measured by this assay.
"""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

from runs.hela.ribosomes import (
    ATP_EQ_PER_RESIDUE, chains, runoff_exposure, synthesis, translation_budget,
)
from .measures import DATA, OUT, read, write, write_json


def weighted_quantiles(values, weights, qs):
    order = np.argsort(values)
    x, w = values[order], weights[order]
    cumulative = np.cumsum(w)
    return np.interp(np.asarray(qs) * cumulative[-1], cumulative, x)


def crossing(times, values, level=.5):
    indices = np.flatnonzero(values <= level)
    if not len(indices):
        return None
    i = int(indices[0])
    if i == 0:
        return float(times[0])
    return float(times[i-1] + (times[i] - times[i-1])
                 * (values[i-1] - level) / (values[i-1] - values[i]))


def model_times(speed, delay, exposure, lengths, weights):
    # Normalize to the first available HAR observation, not an unmeasured t=0.
    t = np.array([38., 74., 109., 144., 179., 214., 348., 1044.])
    p = runoff_exposure(t, lengths, weights, speed, delay, exposure)
    return t, p / p[0] if p[0] > 0 else np.full_like(p, np.nan), p



def predicted_half_time(speed, delay, exposure, lengths, weights, first_s=38.):
    """Absolute time at half of the modeled signal at the first observation."""
    def value(t):
        return float(runoff_exposure(np.array([t]), lengths, weights, speed, delay, exposure)[0])
    target = value(first_s) / 2
    lo, hi = first_s, max(first_s + 1., delay + float(lengths.max()) / speed)
    for _ in range(45):
        mid = (lo + hi) / 2
        if value(mid) > target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2

def generate():
    dest = OUT / "ribosomes"
    paired = read(DATA / "translation/hela_paired_mass_ribosomes.csv")
    observed = read(DATA / "translation/hela_runoff_representative.csv")
    har = sorted((float(r["time_s"]), float(r["HAR_signal"]))
                 for r in observed if r["HAR_signal"])
    times = np.array([r[0] for r in har])
    signal = np.array([r[1] for r in har])
    eme = np.mean([float(r["HAR_EME_signal"]) for r in observed if r["HAR_EME_signal"]])
    if list(times) != [38., 74., 109., 144., 179., 214., 348., 1044.]:
        raise ValueError("Unexpected Fig. 2B sampling times")
    growth = math.log(2) / 24.67
    lengths, s, mt = synthesis(growth)
    lengths, s = lengths[~mt], s[~mt]
    occupancy = s * lengths
    mean_length = float(occupancy.sum() / s.sum())
    quantiles = (.1, .25, .5, .75, .9, .99)
    length_rows = []
    for name, weights in (("chain_synthesis", s), ("ribosome_occupancy", occupancy)):
        qs = weighted_quantiles(lengths, weights, quantiles)
        for q, length in zip(quantiles, qs):
            length_rows.append(dict(weighting=name, quantile=q, length_aa=float(length)))
    write(dest / "length_quantiles.csv", length_rows)
    bins = []
    for low, high in zip((0, 100, 250, 500, 1000, 2000, 5000),
                         (100, 250, 500, 1000, 2000, 5000, float("inf"))):
        mask = (lengths >= low) & (lengths < high)
        bins.append(dict(lower_aa=low, upper_aa=None if math.isinf(high) else high,
                         synthesis_chain_fraction=float(s[mask].sum() / s.sum()),
                         occupancy_fraction=float(occupancy[mask].sum() / occupancy.sum())))
    write(dest / "length_bins.csv", bins)

    # Whole-cell mass is borrowed from the frozen stock. Rescale its composition
    # to the paired source masses as an explicit sensitivity, not a new stock.
    cap = []
    mass_scenarios = [("reference_250pg", 250., None)]
    mass_scenarios += [(f"Seedhom_row_{r['source_row']}", float(r["protein_pg_per_cell"]),
                        float(r["rRNA_28S_copies_per_cell"])) for r in paired]
    for label, mass, subunits in mass_scenarios:
        for doubling_h in (None, 36., 24.67, 18.5):
            growth_rate = 0. if doubling_h is None else math.log(2) / doubling_h
            for speed in (3., 6., 9.):
                # Capacity uses the measured 60S stock as an upper bound only.
                for active_fraction in ((None,) if subunits is None else (.25, .5, 1.)):
                    active = 0. if subunits is None else subunits * active_fraction
                    b = translation_budget(growth_rate, active, speed, protein_pg=mass)
                    cap.append(dict(scenario=label, protein_pg=mass, doubling_h=doubling_h,
                                    growth_h_inv=growth_rate, speed_aa_s=speed,
                                    measured_60S_proxy=subunits, assumed_active_fraction=active_fraction,
                                    cyt_capacity_residues_s=None if subunits is None else b["cyt_capacity_residues_s"],
                                    cyt_demand_residues_s=b["cyt_demand_residues_s"],
                                    mt_demand_residues_s=b["mt_demand_residues_s"],
                                    total_demand_residues_s=b["total_demand_residues_s"],
                                    required_active_cyt_ribosomes=b["required_active_cyt_ribosomes"],
                                    required_fraction_of_60S=None if subunits is None else
                                    b["required_active_cyt_ribosomes"] / subunits,
                                    demand_atp_eq_s=b["demand_atp_eq_s"]))
    write(dest / "capacity.csv", cap)

    # A hypothetical single ATP budget constrains the same translation demand.
    # The reference is a modeled demand, not measured ATP production.
    reference = translation_budget(growth, 0.)
    required = reference["required_active_cyt_ribosomes"]
    energy = []
    for doubling_h in (36., 24.67, 18.5):
        g = math.log(2) / doubling_h
        for active_scale in (.5, 1., 1.5):
            for budget_scale in (.5, .75, 1., 1.25):
                atp = reference["demand_atp_eq_s"] * budget_scale
                b = translation_budget(g, required * active_scale, atp_eq_s=atp)
                energy.append(dict(doubling_h=doubling_h, active_scale=active_scale,
                                   assumed_atp_budget_scale=budget_scale,
                                   available_atp_eq_s=atp, **b))
    write(dest / "shared_energy_budget.csv", energy)

    # Each score uses identical observed time points and normalization within
    # its comparison. The distant 1044 s sample is also scored separately.
    profiles, scores, timing = [], [], []
    for extra_length in (250., 472., 1000.):
        aa, syn, is_mt = synthesis(growth, extra_length=extra_length)
        aa, syn = aa[~is_mt], syn[~is_mt]
        mean = float(np.dot(aa, syn) / syn.sum())
        models = (("distribution", aa, syn),
                  ("single_472", np.array([472.]), np.array([1.])),
                  ("single_matched", np.array([mean]), np.array([1.])))
        for name, lengths_m, syn_m in models:
            for speed in (3., 6., 9.):
                for delay in (0., 15., 30., 60.):
                    for exposure in (0., 300.):
                        t, pred, raw = model_times(speed, delay, exposure, lengths_m, syn_m)
                        if not np.all(np.isfinite(pred)):
                            continue
                        if extra_length == 472:
                            half = predicted_half_time(speed, delay, exposure, lengths_m, syn_m)
                            timing.append(dict(model=name, speed_aa_s=speed, delay_s=delay,
                                               exposure_s=exposure, predicted_half_time_s=half,
                                               predicted_elapsed_after_first_s=half-t[0]))
                        for background in (0., .5 * signal[-1], signal[-1]):
                            y = (signal - background) / (signal[0] - background)
                            y_eme = (signal - background) / (eme - background)
                            residual = pred - y
                            # For EME scale, raw predicts t=0 normalized activity.
                            for interval, mask in (("38_to_348", times <= 348),
                                                   ("all", np.ones(len(times), dtype=bool))):
                                scores.append(dict(model=name, extra_length_aa=extra_length,
                                                   speed_aa_s=speed, delay_s=delay,
                                                   exposure_s=exposure, background_signal=background,
                                                   interval=interval, n=int(mask.sum()),
                                                   rmse=float(np.sqrt(np.mean(residual[mask] ** 2))),
                                                   mae=float(np.mean(np.abs(residual[mask]))),
                                                   EME_scale_rmse=float(np.sqrt(np.mean(
                                                       (raw[mask] - y_eme[mask]) ** 2)))))
                            # Detailed curves at central length and assumed speed,
                            # including alternative delay, exposure and background.
                            if extra_length == 472 and speed == 6:
                                for ti, yi, ye, pi, ri in zip(t, y, y_eme, pred, raw):
                                    profiles.append(dict(model=name, speed_aa_s=speed, delay_s=delay,
                                                         exposure_s=exposure, background_signal=background,
                                                         time_s=ti, observed_first_normalized=yi,
                                                         predicted_first_normalized=pi,
                                                         residual_first_normalized=pi-yi,
                                                         observed_EME_normalized=ye,
                                                         predicted_t0_normalized=ri))
    write(dest / "profiles.csv", profiles)
    write(dest / "scores.csv", scores)
    write(dest / "timing.csv", timing)
    best = min((r for r in scores if r["interval"] == "38_to_348"), key=lambda r: r["rmse"])
    central = translation_budget(growth, 0., protein_pg=250.)
    no_growth = translation_budget(0., 0.)
    small_growth = translation_budget(.01, 0.)
    linear = {}
    for key in ("cyt_demand_residues_s", "mt_demand_residues_s",
                "total_demand_residues_s", "demand_atp_eq_s"):
        linear[key] = dict(intercept=no_growth[key],
                           slope_per_h_inv=(small_growth[key] - no_growth[key]) / .01)
    summary = dict(
        source="Seedhom et al. eLife doi:10.7554/eLife.89015 Fig 2B and 6C/F",
        forecast="Frozen abundance and turnover, 250 pg reference, 225 assigned + 25 unassigned",
        growth_h_inv=growth, assumed_speed_aa_s=6, assumed_ATP_eq_per_residue=ATP_EQ_PER_RESIDUE,
        synthesis_weighted_mean_length_aa=mean_length,
        linear_demand_in_growth_h_inv=linear,
        central_demand={k: central[k] for k in (
            "growth_h_inv", "protein_pg", "speed_aa_s", "cyt_demand_residues_s",
            "mt_demand_residues_s", "total_demand_residues_s",
            "required_active_cyt_ribosomes", "demand_atp_eq_s")},
        observed_half_time_first_normalized_s={str(b): crossing(times, (signal-b)/(signal[0]-b))
                                                for b in (0., .5*signal[-1], signal[-1])},
        best_retrospective_grid_38_to_348=best,
        interpretation=[
            "The 28S count is a 60S proxy, not an active-ribosome measurement.",
            "Mass scaling assumes unchanged composition and intrinsic rates; unassigned mass is 10%.",
            "Unknown unassigned length is varied 250/472/1000 aa and its loss uses the frozen median.",
            "The 6 aa/s assumption and 3/9 alternatives are not measured in these HeLa samples.",
            "HAR signal is relative; first observation at 38 s is the common normalization.",
            "Background 0, half the 1044 s signal, or all of it is assumed. The tail may include long chains.",
            "The 300 s uniform exposure is a sensitivity approximation; puromycin capture need not be uniform.",
            "EME can enhance puromycylation. EME-scale residuals are diagnostic and do not identify absolute signal per ribosome.",
            "At 6 aa/s, the instantaneous distribution reaches half its 38 s signal at 67 s; observed is 107–134 s depending on background.",
            "Additional waits, heterogeneous elongation and assay kinetics can each alter timing. A unique waiting step cannot be inferred.",
            "The 6 aa/s, half-tail-background distribution favors zero delay on the uniform-exposure grid. Delay and exposure remain confounded.",
            "Delay can represent inhibitor entry or initiation arrest; it is not independently measured.",
            "All profile comparisons and the selected grid minimum are retrospective.",
            "Uniform positions, constant speed, immediate arrest after delay and equal signal per ribosome are assumptions.",
            "Termination, pausing, heterogeneous speeds, labeling kinetics and fluorescence background can alter the shape.",
            "No profile measures absolute bulk flux or determines an active fraction."
        ])
    write_json(dest / "summary.json", summary)
    print("HeLa ribosome demand", central["required_active_cyt_ribosomes"],
          "residues/s", central["total_demand_residues_s"], "best retrospective", best)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.parse_args()
    generate()
