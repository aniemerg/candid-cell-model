"""HeLa cytosolic translation capacity and initiation-block runoff.

Stock and intrinsic loss come from the frozen abundance/turnover forecasts.
The 25 pg unassigned stock, its median loss rate, 472-aa length and 110 Da
residue mass are assumptions. A 6 aa/s speed is the capacity assumption in
Seedhom et al., eLife, doi:10.7554/eLife.89015, not a measured HeLa speed.
The active fraction is unknown. The ATP-equivalent budget is shared by
cytosolic and mitochondrial synthesis. Known MT-encoded chains are kept
separate, and unassigned chains are assumed cytosolic.
"""
import csv
from functools import lru_cache
import gzip
import json
import math
from pathlib import Path

import numpy as np

FROZEN = Path(__file__).resolve().parents[2] / "calibration/hela/frozen"
DA_PER_PG = 6.02214076e11
ATP_EQ_PER_RESIDUE = 4.0  # ~2 for tRNA charging and ~2 for elongation GTP
DEFAULT_SPEED = 6.0


@lru_cache(maxsize=1)
def chains():
    """Aligned frozen lengths, copies, intrinsic loss rates and mtDNA flags."""
    with gzip.open(FROZEN / "abundance/copies.csv.gz", "rt", newline="") as f:
        lengths = {r["accession"]: float(r["aa"]) for r in csv.DictReader(f)}
    with gzip.open(FROZEN / "turnover/maintenance.csv.gz", "rt", newline="") as f:
        rows = list(csv.DictReader(f))
    aa = np.array([lengths[r["accession"]] for r in rows])
    copies = np.array([float(r["input_copies"]) for r in rows])
    loss = np.array([float(r["intrinsic_h_inv"]) for r in rows])
    mitochondrial = np.array([r["gene"].startswith("MT-") for r in rows])
    if np.any(aa <= 0) or np.any(copies < 0) or np.any(loss < 0):
        raise ValueError("Require positive lengths and nonnegative stocks and rates")
    return aa, copies, loss, mitochondrial


def synthesis(growth_h_inv, protein_pg=250., unassigned_fraction=.1,
              extra_length=472., extra_loss_h_inv=None):
    """Return length and chain/s arrays, with one additional unassigned pool."""
    if growth_h_inv < 0 or protein_pg <= 0 or not 0 <= unassigned_fraction < 1 or extra_length <= 0:
        raise ValueError("Invalid growth, mass, fraction or length")
    if extra_loss_h_inv is None:
        settings = json.loads((FROZEN / "turnover/settings.json").read_text())
        extra_loss_h_inv = settings["prior"]["typical"]
    if extra_loss_h_inv < 0:
        raise ValueError("Intrinsic loss must be nonnegative")
    aa, copies, loss, mt = chains()
    scale = protein_pg * (1 - unassigned_fraction) / 225.
    s = copies * scale * (loss + growth_h_inv) / 3600.
    extra_aa = protein_pg * unassigned_fraction * DA_PER_PG / 110.
    extra_s = extra_aa / extra_length * (extra_loss_h_inv + growth_h_inv) / 3600.
    return np.append(aa, extra_length), np.append(s, extra_s), np.append(mt, False)


def translation_budget(growth_h_inv, active_ribosomes, speed_aa_s=DEFAULT_SPEED,
                       atp_eq_s=None, protein_pg=250., **stock_options):
    """Physical capacity and replacement demand with one shared energy budget.

    Demand and capacity are residues/cell/s. If supplied, ATP equivalents/s
    constrain total translation. The small known mitochondrial demand is
    reserved first as an explicit allocation assumption. Other cellular
    ATP costs must already have been deducted from the supplied budget.
    """
    if active_ribosomes < 0 or speed_aa_s <= 0 or (atp_eq_s is not None and atp_eq_s < 0):
        raise ValueError("Invalid active ribosomes, speed or energy budget")
    aa, s, mt = synthesis(growth_h_inv, protein_pg=protein_pg, **stock_options)
    mt_demand = float(np.dot(aa[mt], s[mt]))
    cyt_demand = float(np.dot(aa[~mt], s[~mt]))
    rib_capacity = active_ribosomes * speed_aa_s
    energy_capacity = float("inf") if atp_eq_s is None else atp_eq_s / ATP_EQ_PER_RESIDUE
    mt_realized = min(mt_demand, energy_capacity)
    cyt_realized = min(cyt_demand, rib_capacity, max(0., energy_capacity - mt_realized))
    realized = mt_realized + cyt_realized
    return dict(growth_h_inv=growth_h_inv, protein_pg=protein_pg, speed_aa_s=speed_aa_s,
                active_ribosomes=active_ribosomes, cyt_capacity_residues_s=rib_capacity,
                cyt_demand_residues_s=cyt_demand, mt_demand_residues_s=mt_demand,
                total_demand_residues_s=cyt_demand + mt_demand,
                required_active_cyt_ribosomes=cyt_demand / speed_aa_s,
                demand_atp_eq_s=(cyt_demand + mt_demand) * ATP_EQ_PER_RESIDUE,
                realized_residues_s=realized, used_atp_eq_s=realized * ATP_EQ_PER_RESIDUE,
                unmet_residues_s=cyt_demand + mt_demand - realized)


def runoff(times_s, aa, synthesis_chains_s, speed_aa_s=DEFAULT_SPEED, delay_s=0.):
    """Residual cytosolic ribosomes after initiation stops, normalized at t=0.

    Uniform positions along each translated chain give s_i*max(L_i-v*t,0)/v
    occupied ribosomes. Delay represents an effective time to inhibit initiation.
    It is an illustrative parameter, not an identified mechanistic rate.
    """
    t = np.asarray(times_s, dtype=float)
    aa, s = np.asarray(aa, dtype=float), np.asarray(synthesis_chains_s, dtype=float)
    if np.any(t < 0) or speed_aa_s <= 0 or delay_s < 0 or aa.shape != s.shape:
        raise ValueError("Invalid runoff inputs")
    initial = float(np.dot(s, aa))
    if initial <= 0:
        raise ValueError("Positive synthesis required")
    elapsed = np.maximum(t - delay_s, 0.)
    return np.array([np.dot(s, np.maximum(aa - speed_aa_s * x, 0.)) / initial
                     for x in elapsed.flat]).reshape(t.shape)


def runoff_exposure(times_s, aa, synthesis_chains_s, speed_aa_s=DEFAULT_SPEED,
                    delay_s=0., exposure_s=0.):
    """Bracket assay exposure with an optional uniform time average.

    This average is a sensitivity model for labeling, not an identified
    puromycin capture kernel. Exposure zero gives the instantaneous signal.
    """
    if exposure_s < 0:
        raise ValueError("Exposure must be nonnegative")
    if exposure_s == 0:
        return runoff(times_s, aa, synthesis_chains_s, speed_aa_s, delay_s)
    times = np.asarray(times_s, dtype=float)
    aa, s = np.asarray(aa, dtype=float), np.asarray(synthesis_chains_s, dtype=float)
    if np.any(times < 0) or speed_aa_s <= 0 or delay_s < 0 or aa.shape != s.shape:
        raise ValueError("Invalid exposure inputs")
    initial = float(np.dot(s, aa))
    if initial <= 0:
        raise ValueError("Positive synthesis required")
    values = []
    for t in times.flat:
        # Integrate each linear runoff segment, including any pre-block delay.
        waiting = min(exposure_s, max(0., delay_s - t))
        start = max(0., t - delay_s)
        end = max(0., t + exposure_s - delay_s)
        integral = (np.maximum(aa - speed_aa_s * start, 0.) ** 2
                    - np.maximum(aa - speed_aa_s * end, 0.) ** 2) / (2 * speed_aa_s)
        values.append((waiting * initial + float(np.dot(s, integral))) / (exposure_s * initial))
    return np.array(values).reshape(times.shape)
