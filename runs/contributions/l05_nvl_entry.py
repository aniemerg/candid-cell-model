"""O15381 P19338. PMID 21474449 supports RNA-dependent association
of NVL2 with nucleolin during nucleolar localization. PMID 2914325
supports nucleolin shuttling. Follow the inward leg for the finite
cytosolic pulse of l05_nucleolin. Treat RNA occupancy as permissive.
Keep marks distinct with equal import and targeting rates in the
absence of a measured methylation effect. Pool import work.

Supply nucleoplasmic NVL2 assemblies in place of part of the active
input. Vary cytosolic nucleolin and compare WDR74 release and free
RIOK1. Count each nuclear nucleolin with its own cytosolic precursor
and each localized NVL2 in the l06_nvl balance through retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import l05_nucleolin as ncl
from runs.contributions.l06_nvl import active
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class NvlEntry(Component):
    source = (
        "Assume a brief recruitment encounter with negligible nucleolin "
        "occupancy. Use 1 T entry and 1 T targeting at unit nucleolin "
        "as in other nuclear factor pulses. ATPase action follows in l06_nvl."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    targeting = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=outside, target=inside, rate=transit * outside)
    deliver = cycle(rate=targeting * inside * waiting,
                    per_cycle=[move(1, waiting, localized)], publish_extent=True)


plain, marked, waiting = (cell.stock(nucleus, name, U) for name in (
    "nucleolar_nucleolin", "nucleolar_nucleolin_sdma", "nucleoplasmic_nvl2_sets",
))
parts: tuple[Component, ...] = (
    Access(pool=ncl.cargo).named("cytosolic_nucleolin_access"),
    Access(pool=waiting).named("nvl2_targeting_access"),
    NvlEntry(outside=ncl.cargo, inside=plain, waiting=waiting, localized=active).named("ncl_nvl2"),
    NvlEntry(outside=ncl.di, inside=marked, waiting=waiting, localized=active).named("sdma_ncl_nvl2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (plain, marked, waiting)}
