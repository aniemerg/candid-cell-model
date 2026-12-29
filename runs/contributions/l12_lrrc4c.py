"""Optional postsynaptic surface cohort. doi:10.1038/nn1763 supports
NGL family tail binding to PSD-95 and isoform-selective extracellular
contacts. PMID 23986473 places LAR in cis with presynaptic netrin-G1.
Keep that side as a boundary input instead of spending this cell's
PTPRF. Track PSD-95 partition with the existing NR2B route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_scribble import dlg4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NetrinContact(Component):
    source = (
        "One opposed netrin-G1 site per surface NGL-1. Assume stable "
        "PSD-95 retention requires trans engagement and resolves before "
        "contact loss. Borrow l08_dlg4 association and 4 T residence. "
        "Treat localized PSD-95 as spatially restricted, without "
        "assuming that its other PDZ domains are chemically blocked."
    )
    receptor: Stock = reads_amount(U)
    opposed: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(contact, capacity=limit * contact, grant=proportional)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    attach = cycle(rate=encounter * receptor * opposed,
                   per_cycle=[move(1, receptor, contact), spend(1, opposed)])
    detach = cycle(rate=off * contact, per_cycle=[move(1, contact, receptor), form(1, opposed)])
    recruit = cycle(rate=encounter * contact * scaffold,
                    per_cycle=[move(1, contact, retained), spend(1, scaffold)], publish_extent=True)
    release = cycle(rate=off * retained, per_cycle=[move(1, retained, contact), form(1, scaffold)])


receptor, opposed, contact, retained = (
    cell.stock(cytosol, name, U) for name in (
        "surface_lrrc4c", "apposed_ntng1", "ntng1_lrrc4c", "ntng1_lrrc4c_dlg4",
    )
)
parts: tuple[Component, ...] = (
    NetrinContact(receptor=receptor, opposed=opposed, contact=contact, scaffold=dlg4, retained=retained),
)
# At equal NR2B input vary opposed sites. Both contacts hold a receptor
# and one apposed site. Include retained once in the DLG4 balance.
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, opposed, contact, retained)}
