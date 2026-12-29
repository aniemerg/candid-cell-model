"""R-HSA-8854628 assigns three K63-linked chain units starting
at K839. PMID 20427281 supports VLDLR clearance by IDOL. Compare
PCSK9 capture and LDLR ubiquitination at fixed donor charge. Count
one VLDLR throughout, with 1, 2, 3 and 3 Ub respectively in the
four added pools. Endosomal commitment leaves fate open.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_mylip import IdolSorting, active, charged, e2
from runs.contributions.l09_vldlr import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VldlrInitiation(Component):
    source = (
        "Interpret existing active MYLIP units as dimers. Assume "
        "UBE2D delivery as for LDLR (PMID 23419260), returning one "
        "spent E2 per transfer. Match LDLR 1/(U² T) encounter."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    rate_constant = parameter(1 / (U * U * T), nonnegative=True)
    initiate = cycle(rate=rate_constant * ligase * donor * receptor,
                     per_cycle=[move(1, receptor, tagged), move(1, donor, spent)],
                     publish_extent=True)


class VldlrExtension(IdolSorting):
    source = (
        "Use both LDLR steps for extension at 1/(U² T) each. "
        "Assume clathrin-independent 1/T commitment after third Ub."
    )


mono, di, tri, internal = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_vldlr_k839_ub", "surface_vldlr_k839_ub2",
    "surface_vldlr_k839_ub3", "endosomal_vldlr_k839_ub3",
))
parts: tuple[Component, ...] = (
    VldlrInitiation(ligase=active, donor=charged, spent=e2, receptor=surface, tagged=mono),
    VldlrExtension(enzyme=active, donor=charged, spent=e2, receptor=mono,
                   first=di, extended=tri, committed=internal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
