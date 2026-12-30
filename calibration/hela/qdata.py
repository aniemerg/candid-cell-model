"""Observed HeLa fractions, abundance scenarios and stoichiometric bounds."""
from dataclasses import dataclass
import math

import numpy as np

from runs.hela.context import Context
from runs.hela.queuine import KCAT_H, SPECIES, K_TRANSPORT_NM
from .measures import DATA, OUT, read, write

DOSES = (1000, 10)
TIMES = np.array([0., .5, 1., 1.5, 2., 3., 4., 6., 8., 16.])
ANTICODON = ("His-GTG", "Asn-GTT", "Asp-GTC", "Tyr-GTA")  # DNA notation, G34 only
FORMS = ("Q", "Q", "Q+manQ", "Q+galQ", "Q", "Q")
LABELS = (*SPECIES, "Asp_Q", "Tyr_Q")


@dataclass(frozen=True)
class Assays:
    # First dimension is dose, second trajectory, third sampling time.
    measured: np.ndarray
    initial: np.ndarray


def assays():
    rows = read(DATA / "zhang/measurements.csv")
    observed = np.full((2, 6, len(TIMES)), np.nan)
    for row in rows:
        if row["assay"] == "derived":
            continue
        j = SPECIES.index(row["tRNA"])
        if row["panel"].startswith("S3"):
            j += 2
        i, k = DOSES.index(int(row["dose_nM"])), list(TIMES).index(float(row["time_h"]))
        if row["form"] != FORMS[j] or np.isfinite(observed[i, j, k]):
            raise ValueError("Ambiguous observation")
        observed[i, j, k] = float(row["fraction"])
    if not np.isfinite(observed).all():
        raise ValueError("Incomplete schedule")
    initial = observed[:, :, 0].copy()
    # Equal-weight projection at t=0 only. The downstream amount cannot
    # be negative. Keep original starts and all later values unchanged in y.
    for i in range(2):
        for j in (2, 3):
            if initial[i, j+2] > initial[i, j]:
                initial[i, j] = initial[i, j+2] = (initial[i, j] + initial[i, j+2]) / 2
    return Assays(observed, initial)


def pool_scenarios(c=Context(), total=30_000_000.):
    """Estimated amounts. Different platforms have different biases.

    Kirchner et al., Fig 4C protein-independent microarray ratios. Forrest
    et al. GSE138292 fractions of nuclear elongator tRNA reads. The 3e7
    total HeLa tRNAs is an estimate (doi:10.1096/fasebj.14.2.242).
    The last two scenarios keep the pilot's four-pool scale of 2 µM and
    only change composition. No cross-platform mixing or absolute claim.
    """
    source = DATA / "trna_abundance"
    a = {r["amino_acid"]: float(r["panel_normalized_fraction"])
         for r in read(source / "array_four_pool_scenario.csv")}
    s = {r["source_anticodon_dna"]: float(r["mean_fraction"])
         for r in read(source / "forrest_hela_anticodons.csv")}
    array = np.array([a[g] for g in SPECIES])
    seq = np.array([s[g] for g in ANTICODON])
    return dict(equal=np.full(4, .5), array=array * total / c.copies_per_u,
                sequence=seq * total / c.copies_per_u, array_ratio=2 * array / array.sum(),
                sequence_ratio=2 * seq / seq.sum())


def bounds(output=OUT):
    """Minimum flux without selective changes in tRNA abundance.

    A stationary pool gains at least Δ(f*P) over a sampled interval. With
    new G synthesis, dilution or retirement this underestimates required
    exchange. These are conditional arithmetic bounds on observed means.
    They can be inflated by noise, especially across adjacent time points.
    """
    obs = assays()
    c = Context()
    maximum = min(c.amount("QTRT1"), c.amount("QTRT2"))
    active = c.tgt()[2]
    rows, overview = [], []
    for scenario, pools in pool_scenarios(c).items():
        for i, dose in enumerate(DOSES):
            y = obs.measured[i, :4]
            required = {}
            for interval in ("from_start", "successive"):
                need = []
                for k in range(1, len(TIMES)):
                    j = 0 if interval == "from_start" else k-1
                    change = np.maximum(0., y[:, k] - y[:, j]) * pools
                    v = float(change.sum() / (TIMES[k] - TIMES[j]))
                    entry = v * (1 + K_TRANSPORT_NM / dose)
                    # Minimal net flux from start assumes no initial free base.
                    need.append(v)
                    rows.append(dict(scenario=scenario, dose_nM=dose, interval=interval,
                                     t0_h=TIMES[j], t1_h=TIMES[k], required_uM_h=v,
                                     q_uptake_vmax_floor_uM_h=entry if j == 0 else None,
                                     required_exchanges_cell_h=v*c.copies_per_u,
                                     kcat_floor_per_s_all_paired=v/(maximum * 3600),
                                     ratio_to_assay_all_paired=v/(maximum*KCAT_H),
                                     ratio_to_assay_assembled=v/(active*KCAT_H),
                                     **{f"gain_{g}_uM": a for g, a in zip(SPECIES, change)}))
                required[interval] = max(need)
            overview.append(dict(scenario=scenario, dose_nM=dose, pool_uM=float(sum(pools)),
                                 estimated_chains=int(round(maximum*c.copies_per_u)),
                                 assumed_active_dimer=int(round(active*c.copies_per_u)),
                                 maximum_all_paired_uM_h=maximum*KCAT_H,
                                 maximum_assembled_uM_h=active*KCAT_H,
                                 from_start_floor_uM_h=required["from_start"],
                                 successive_floor_uM_h=required["successive"],
                                 from_start_ratio_all_paired=required["from_start"]/(maximum*KCAT_H),
                                 from_start_ratio_assembled=required["from_start"]/(active*KCAT_H),
                                 **{f"{g}_uM": a for g, a in zip(SPECIES, pools)}))
    write(output / "pulse/capacity_intervals.csv", rows)
    write(output / "pulse/capacity.csv", overview)
    for r in overview:
        print(r["scenario"], r["dose_nM"], "nM",
              f'pool {r["pool_uM"]:.3g} µM, from start {r["from_start_floor_uM_h"]:.3g} µM/h',
              f'({r["from_start_ratio_all_paired"]:.2f} x all-paired ceiling)')


if __name__ == "__main__":
    bounds()
