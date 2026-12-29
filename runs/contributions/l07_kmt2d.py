"""Enhancer-associated KMT2D uses the common exchangeable WRAD set.

R-HSA-5637686, PMID 24368734. Mammalian differentiation data support
both mono and dimethylation with partial KMT2C redundancy. Model only
the accessible enhancer fraction in a permissive muscle or adipocyte
context. Access is a bulk proxy. Extra partners such as PTIP are
implicit. No assumption of automatic enhancer activation.

At fixed WRAD supply compare zero and 0.5 U available KMT2D with
KMT2C present. Follow K4me1 capture into me2, SAGA recruitment and
KMT2B competition for WRAD. Count the new assembly in the WRAD sum
and its catalytic subunit in free plus assembled KMT2D. One SAH per
transfer, so passage through both steps costs two SAM per K4 position.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions.l07_kmt2a import K4Transfer, kmt2a, me0, me1, me2, sam, sah
from runs.contributions.l07_kmt2b import WradExchange, free_a
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class EnhancerKmt2d(K4Transfer):
    source = (
        "PMID 24368734. Borrow KMT2A open-site 0.3/(U² T) dilute rate "
        "for two independent encounters. Buffer protons."
    )


free_d = cell.stock(nucleus, "wrad_free_kmt2d", U)
active = cell.stock(nucleus, "assembled_kmt2d_wrad", U)
start: dict[Stock, Quantity] = {free_d: 0 * U, active: 0 * U}
parts: tuple[Component, ...] = (
    WradExchange(original=kmt2a, released=free_a, catalyst=free_d,
                 assembled=active).named("wrad_kmt2d_exchange"),
    *(EnhancerKmt2d(enzyme=active, substrate=before, product=after, donor=sam, spent=sah,
                    opened=ac.opened, closed=ac.closed).named(f"kmt2d_{step}")
      for step, before, after in (("mono", me0, me1), ("di", me1, me2))),
    RemodelerAccess(pool=free_d).named("wrad_free_kmt2d_access"),
    # WRAD return here and PPARG-site recruitment in l04_acsl1_pparg both draw on the assembly.
    RemodelerAccess(pool=active).named("assembled_kmt2d_wrad_access"),
    pt.synthesis(free_d, 0 * U / T, source="Optional enhancer-competent KMT2D pulse."),
    pt.degradation(free_d, 0.05 / T, source="Borrow free KMT2C 20 T lifetime and bound protection."),
)
