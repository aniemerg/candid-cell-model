"""O00566 Q9NQZ2. PMID 28813493 describes Mpp10-Utp3 contact.
Nucleic Acids Res 52:9671 (2024), Fig 1 and KPNA3 observations,
support UTP3-assisted human MPP10 localization. Model this direction
through an illustrative KPNA3 (importin alpha-4) and
KPNB1. No reciprocal activation inferred. Count one of each partner
per occupied state. Pool nucleolar arrival into final separation.

At equal MPP10 pulse vary UTP3 for IMP4 recruitment and KPNB1
competition. Count UTP3 and cargo in pair, adapted and loaded,
KPNA3 in the latter two and CAS return. Keep delivered UTP3 in
the nucleus for this short pulse. Nuclear MPP10 turnover stays
with the trimer module.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share,
    spend,
)
from runs.contributions.l05_mpp10 import mpp10
from runs.contributions import l08_kpna6 as imp, l08_cse1l as ret
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class EscortPair(Component):
    source = "Assume 1 T unit-input loading and separation like KPNA6."
    factor: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    associate = cycle(rate=binding * factor * chain,
                      per_cycle=[spend(1, factor), spend(1, chain), form(1, pair)])
    separate = cycle(rate=release * inside,
                     per_cycle=[spend(1, inside), form(1, retained), form(1, delivered)], publish_extent=True)


class Utp3Transport(imp.KeapImport):
    source = "NAR 52:9671. Assume KPNA6-like encounter rates for KPNA3 carrying UTP3:MPP10."


factor, chain, pair, adapter, adapted, loaded = (cell.stock(cytosol, name, U) for name in (
    "free_utp3", "new_mpp10", "utp3_mpp10", "free_kpna3", "kpna3_utp3_mpp10", "kpnb1_kpna3_utp3_mpp10",
))
inside, retained, nuclear, returning = (cell.stock(nucleus, name, U) for name in (
    "utp3_mpp10", "nucleolar_utp3", "free_kpna3", "cas_ran_gtp_kpna3",
))
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    EscortPair(factor=factor, chain=chain, pair=pair, inside=inside, retained=retained, delivered=mpp10),
    Utp3Transport(adapter=adapter, cargo=pair, pair=adapted, beta=imp.target, loaded=loaded,
                  ran=imp.ran_gtp, complexed=imp.complexed, inside=nuclear, delivered=inside),
    ret.CasReturn(adapter=nuclear, mobile=adapter, bound=returning, **ret.common).named("cas_kpna3"),
    SharedDraw(pool=retained).named("nucleus_nucleolar_utp3_shared_draw"),
    # UTP3:MPP10 here and released NICD1 (l04_nicd1_import) both draw free KPNA3.
    SharedDraw(pool=adapter).named("cytosol_free_kpna3_shared_draw"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (factor, chain, pair, adapter, adapted, loaded, inside, retained, nuclear, returning)
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=pair).named("bl_l05_utp3_pair_access"),
)
