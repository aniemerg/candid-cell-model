"""Return H3K36me1 to me0 and resolve the path back to DNMT3A docking.

R-HSA-4722133 and doi:10.1080/19491034.2018.1498707 support the
JmjC-containing long KDM2B alternative. Use only the nuclear fraction
outside the existing BCOR sets. Do not extend KDM2A to this step given
uncertain me1 activity (PMC8120640). Use buffered Fe and O2 as for KDM4A.
NSD2 nucleosome recognition (doi:10.1038/s41586-020-03069-8) supports
K36 dimethylation. Assume two distributive transfers with equal rates.

Compare 1 U me1 with or without long KDM2B. Conversion to me0 costs
one additional SAM to restore me2, delaying DNMT3A recruitment under
finite donor supply. Conserve the pulsed me0+me1+me2+me3 cohort and
count one SAH per transfer. No sites added to the generic baseline.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l03_bbox1 as carbon, l07_kdm4a as k36, l07_kmt2a as donor
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class KDM2BLoss(k36.K36Loss):
    source = "R-HSA-4722133. Borrow 0.5/(U² T) from the neighboring KDM2A step."


class NSD2Transfer(donor.K4Transfer):
    source = "Assume KMT2A-like 0.3/(U² T) transfer with the same accessible fraction."


me0 = cell.stock(nucleus, "h3k36_me0", U)
released = cell.stock(nucleus, "kdm2b_formaldehyde", U)
long_form = cell.stock(nucleus, "active_long_kdm2b", U)
nsd2 = cell.stock(nucleus, "active_nsd2", U)
start: dict[Stock, Quantity] = {me0: 0 * U, released: 0 * U, long_form: 1 * U, nsd2: 1 * U}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=k36.me1).named("h3k36_me1_access"),
    KDM2BLoss(enzyme=long_form, substrate=k36.me1, product=me0, keto=carbon.keto,
              succinate=carbon.succinate, gas=carbon.gas, released=released),
)
for enzyme in (long_form, nsd2):
    parts += (
        synthesis(enzyme, 0.25 * U / T, source="Assume nuclear replacement at 1 U."),
        degradation(enzyme, 0.25 / T, source="Borrow KDM4A's 4 T lifetime."),
    )
for label, before, after in (("mono", me0, k36.me1), ("di", k36.me1, k36.me2)):
    parts += (
        NSD2Transfer(enzyme=nsd2, substrate=before, product=after, donor=donor.sam,
                     spent=donor.sah, opened=ac.opened, closed=ac.closed).named("nsd2_" + label),
    )
