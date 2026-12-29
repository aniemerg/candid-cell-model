"""Q8WVI0, PMID 34969438. UQCC5 binds newly made MT-CYB.
Adopt the UniProt COMB assignment by similarity. Resolve a
UQCC1:2:4 scaffold, UQCC5 and UQCC6. Assume one of each per
new site and simultaneous recruitment of the two accessory chains.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_tom_transit import TomTransit, free as pore
from runs.contributions.l03_uqcc6 import free
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class CombAssembly(Component):
    source = (
        "Use one T for unit partners as for capture of CYTB. "
        "Assume prompt inner membrane insertion after outer "
        "transit. Neglect loss and dissociation in this pulse."
    )
    scaffold: Stock = reads_amount(U)
    fifth: Stock = reads_amount(U)
    sixth: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    joining = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=joining * scaffold * fifth * sixth,
                     per_cycle=[move(1, scaffold, site), spend(1, fifth), spend(1, sixth)],
                     publish_extent=True)


message, engaged, precursor, bound = (
    cell.stock(cytosol, "uqcc5_" + label, U) for label in ("mrna", "ribosomes", "precursor", "tom_bound")
)
scaffold = cell.stock(matrix, "uqcc1_uqcc2_uqcc4", U)
fifth = cell.stock(matrix, "inserted_uqcc5", U)
sixth = cell.stock(matrix, "inserted_uqcc6", U)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_uqcc5"),
    TomTransit(pore=pore, cargo=precursor, engaged=bound, delivered=fifth).named("uqcc5_passage"),
    CombAssembly(scaffold=scaffold, fifth=fifth, sixth=sixth, site=free),
)
# With preassembled sites withheld, vary UQCC5 and compare CYTB
# loss. Each new COMB remains free or occupied across multiple uses.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (message, engaged, precursor, bound, scaffold, fifth, sixth)
}
