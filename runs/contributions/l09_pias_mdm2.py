"""R-HSA-3000434. PMID 12393906 supports PIAS1-dependent SUMO
conjugation to MDM2 in cultured mammalian cells. Select the PIAS1
alternative only. Model ARF-independent access in parallel to the
ARF-assisted cohort and share the original reset and CASP2 routes.
A bound complex temporarily withholds one PIAS1 from SATB1 and one
unmodified MDM2 from cleavage.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_arf import mdm, modified, charged, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pias1 import pias1
from runs.nuclear_inventory import cell, nucleus


class MdmDocking(BAF45Binding):
    source = "Assume one PIAS1 per MDM2 using SATB1 encounter 1/(U T) and release 0.5/T."


class MdmConjugation(Component):
    source = (
        "Borrow SATB1 1 T transfer at unit charged UBC9. One SUMO1 "
        "per event. Assume protection of the docked substrate and "
        "rapid enzyme release upon transfer."
    )
    bound: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * bound * loaded,
                per_cycle=[move(1, bound, product), form(1, enzyme), move(1, loaded, spent)],
                publish_extent=True)


bound = cell.stock(nucleus, "pias1_mdm2", U)
parts: tuple[Component, ...] = (
    MdmDocking(scaffold=pias1, partner=mdm, assembled=bound),
    Access(pool=bound).named("pias1_mdm2_access"),
    MdmConjugation(bound=bound, product=modified, enzyme=pias1, loaded=charged, spent=free),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
