"""Extend the paired MSL2 cohort from H3K79me1 through me2 and me3.

Q8TEK3 RHEA:60328, PMID 12123582. PMC4650758 supports distributive
Dot1 catalysis. Reuse l09_msl2's nuclear DOT1L and the actual me1
products. Extrapolate the first-step K34ub enhancement to each later
transfer. No equivalence to H2BK120ub assumed. Preserve MSL2 access
to free K34 regardless of K79 state, so neither order traps a dimer.

Compare at equal donor supply and different DOT1L abundance. MSL2
now encounters the higher states, and additional SAM use competes
with KMT2A. Count all eight states once for paired sites, all four
ubiquitinated forms for donor packages and one, two or three SAH
per mono, di or trimethylated pair. No erasure over this pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l09_msl2 as first
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l09_spop import nuclear_donor, Tagging
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class HigherTransfer(first.K79Transfer):
    source = (
        "Q8TEK3. The two inputs are K34-unmodified or tagged at the "
        "preceding K79 methyl state. Borrow 0.15 and 0.3/(U² T), "
        "respectively, as dilute rates without processivity."
    )


di = cell.stock(nucleus, "h3k79me2_only", U)
di_ub = cell.stock(nucleus, "h2bk34ub_h3k79me2", U)
tri = cell.stock(nucleus, "h3k79me3_only", U)
tri_ub = cell.stock(nucleus, "h2bk34ub_h3k79me3", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (di, di_ub, tri, tri_ub)}
parts: tuple[Component, ...] = (
    Access(pool=first.methyl).named("k79me1_access"),
    Access(pool=di).named("k79me2_access"),
)
for state, before, before_ub, after, after_ub in (
    ("me2", first.methyl, first.both, di, di_ub),
    ("me3", di, di_ub, tri, tri_ub),
):
    parts += (
        HigherTransfer(enzyme=first.dot, unmarked=before, tagged=before_ub, methyl=after,
                       both=after_ub, donor=sam, spent=sah).named("dot1l_" + state),
        Tagging(ligase=first.msl, donor=nuclear_donor, client=after,
                tagged=after_ub).named("write_k34_after_k79" + state),
    )
