"""Finish the DAXX-dependent branch of SUMO1-CBP repression.

PMID 16287980 supports HDAC2 recruitment via DAXX. Q92769 RHEA:58196
and PMID 37137925 support K27ac removal in a SIN3B context. Extrapolate
that substrate to the DAXX-recruited enzyme and use shared acetylated
tails as an accessibility proxy. No assertion of locus specificity.
Count a recruitment-competent pool outside preassembled CoREST and NuRD.
Only bound enzyme acts here. Release precedes CBP-DAXX dissociation.

Compare matched SUMO-CBP supply at 0 and 0.1 U available HDAC2. The
recruited state carries one CBP, SUMO1, DAXX and HDAC2 each. Each
hydrolysis returns one K27 site to PRC2 and CREBBP, lowers reader
signal and releases acetate. Water is buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_cbpsum import held
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sin3b import Sin3bErasure
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked
from runs.protein_turnover import synthesis, degradation


class DaxxRecruitment(BAF45Binding):
    source = "PMID 16287980. Match DAXX binding at 1/(U T) with 2 T residence."


class HDAC2Erasure(Sin3bErasure):
    source = "PMID 37137925. Borrow l07_sin3b K27ac coefficient across contexts provisionally."


free = cell.stock(nucleus, "free_hdac2", U)
bound = cell.stock(nucleus, "sumo1_crebbp_daxx_hdac2", U)
acetate = cell.stock(nucleus, "daxx_hdac2_acetate", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, bound, acetate)}
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional nuclear HDAC2 supply outside assembled pools."),
    degradation(free, 0.1 / T, source="Borrow CoREST 10 T lifetime for unbound input."),
    RemodelerAccess(pool=free).named("hdac2_access"),
    RemodelerAccess(pool=held).named("sumo1_crebbp_daxx_access"),
    DaxxRecruitment(scaffold=held, partner=free, assembled=bound),
    HDAC2Erasure(catalyst=bound, substrate=acetylated, available=unmarked, product=acetate),
)
