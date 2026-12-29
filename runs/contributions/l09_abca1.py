"""O95477, PMID 24097981. Reconstituted ABCA1 phospholipid transport
supports outward PC movement. Use only the ATP8B2-accessible surface
cohort. The product remains in the outer leaflet, without assuming
apoA-I availability or assigning net cholesterol export.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_atp8b2 import inner, outer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OutwardPC(Component):
    source = (
        "Assume one ATP hydrolyzed per PC as in the UniProt formal "
        "reaction. Borrow the low-load ATP8B2 1/T hazard at unit "
        "ATP and carrier to isolate opposed directions. Water and "
        "protons buffered. Inner plus outer PC remains constant."
    )
    active: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    expose = cycle(rate=activity * active * inner * atp,
                   per_cycle=[move(1, inner, outer), move(1, atp, adp), form(1, pi)])


active = cell.stock(cytosol, "surface_active_abca1", U)
parts: tuple[Component, ...] = (
    OutwardPC(active=active, inner=inner, outer=outer, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(active, 0.05 * U / T, source="Assume surface delivery balancing 1 U carrier."),
    degradation(active, 0.05 / T, source="Borrow 20 T surface lifetime of KCC1."),
    # Surface loss here and PLTP binding in l08_pltp_abca1 both draw free ABCA1.
    Access(pool=active).named("surface_abca1_access"),
)
start: dict[Stock, Quantity] = {active: 1 * U}
