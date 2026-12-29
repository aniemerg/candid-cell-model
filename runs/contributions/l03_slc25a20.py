"""R03 O43772 50009 (EXP) and 50022 (TAS). Keep the existing
l03_bbox1 antiporter and CPT2. Vary initial carrier or stop replacement
to vary delivery. Follow C16 only to its first dehydrogenation.

https://pmc.ncbi.nlm.nih.gov/articles/PMC6597861/ compares recombinant
human VLCAD and LCAD with 25 micromolar palmitoyl-CoA. Include VLCAD
as one available route, with FAD loaded. Omit oxygen side reactions.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_bbox1 import acyl_m, carrier
from runs.contributions.l10_etf import oxidized, radical
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LongChainOxidation(Component):
    source = (
        "Borrow l10_etf MCAD sequential one-electron transfers and the "
        "illustrative 0.2/(U² T) coefficient for VLCAD. Assume common "
        "oxidized ETF is available at 2/T across chain lengths."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activity = parameter(0.2 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(acceptor, capacity=limit * acceptor, grant=proportional)
    transfer = cycle(
        rate=activity * active * donor * acceptor,
        per_cycle=[spend(1, donor), spend(2, acceptor), form(1, product), form(2, reduced)],
        publish_extent=True,
    )


vlcad = cell.stock(matrix, "active_vlcad", U)
enoyl = cell.stock(matrix, "trans_2_hexadecenoyl_coa", U)
oxidation = LongChainOxidation(active=vlcad, donor=acyl_m, product=enoyl,
                               acceptor=oxidized, reduced=radical)
# TIMM9-mediated insertion now supplies the carrier from its precursor.
parts: tuple[Component, ...] = (
    oxidation,
    synthesis(vlcad, 0.05 * U / T, source="Assume balanced VLCAD delivery."),
    degradation(vlcad, 0.05 / T, source="Borrow illustrative PDK4 20 T lifetime."),
    degradation(carrier, 0.05 / T, source="Assume 20 T residence after insertion."),
)
start: dict[Stock, Quantity] = {vlcad: 1 * U, enoyl: 0 * U}
