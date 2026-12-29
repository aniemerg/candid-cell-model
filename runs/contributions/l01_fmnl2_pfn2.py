"""R-HSA-5665751. Resolve one PFN2:ACTB handoff per FMNL2 end.

PMID 22608513 supports profilin-dependent extension. Select the
Reactome PFN2 alternative. Keep buffered profilin for the background
free-monomer route only. During loading neither background growth
nor end detachment can use that end. At equal CDC42 compare EVL
extension and the sum of FMNL2 routes with varying PFN2 input.

Each loaded state holds one FMNL2 unit, GTP-CDC42, one end, one
terminal and one incoming ACTB, and a PFN2. After addition the end
remains occupied by an equivalent terminal ACTB. Return PFN2 only
after incorporation, with nucleotide buffered as in l12_fmnl2_end.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_pfn2 import bound, free
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_fmnl2_end import filament, growing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProfilinDock(TransContact):
    source = (
        "Assume 1/(U T) capture matching l12_evl extension scale, "
        "2 T residence before escape in absence of incorporation."
    )


class ProfilinDelivery(Component):
    source = "Assume one addition per T per loaded end, matching background growth at 1 U ACTB."
    loaded: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    profilin: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    add = cycle(rate=turnover * loaded, publish_extent=True,
                per_cycle=[move(1, loaded, end), form(1, polymer), form(1, profilin)])


loaded = cell.stock(cytosol, "cdc42_fmnl2_end_pfn2_actb", U)
parts: tuple[Component, ...] = (
    ProfilinDock(receptor=growing, sites=bound, occupied=loaded),
    ProfilinDelivery(loaded=loaded, end=growing, polymer=filament, profilin=free),
    Access(pool=growing).named("fmnl2_end_access"),
    Access(pool=loaded).named("fmnl2_handoff_access"),
)
start: dict[Stock, Quantity] = {loaded: 0 * U}
