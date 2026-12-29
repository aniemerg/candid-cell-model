"""PMID 20074548, human DHHC19 with R-Ras in heterologous cells.
PMC3442799 supports palmitoylation-dependent vesicular trafficking
to ruffles. Transfer to a conditional human coexpression pulse.
Replace direct l01_rras input by prenylated GTP-loaded Golgi cargo.
PI3K recruitment and reset start only at the surface. Liver totals
and turnover (PMIDs 35579278, 29449567) do not resolve this pool.

Compare PI3K capture and PIP3 at fixed cargo with variable ZDHHC19.
Count RRAS in precursor, carrier, active, engaged and reset forms.
All but precursor carry the single added chain during this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l01_rras import active
from runs.contributions.l03_bbox1 import acyl_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RasDelivery(Component):
    source = (
        "Cytoplasmic membrane faces. Lump autoacylation and transfer "
        "at the l11_zdhhc15 unit-input rate of 0.25/T per site. "
        "Assume abundant carriers and mean 1 T delivery, half the "
        "surface reset time. Ignore hydrolysis in transit."
    )
    enzyme: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    transfer = parameter(0.25 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    acylate = cycle(rate=transfer * enzyme * donor * golgi,
                    per_cycle=[move(1, donor, released), move(1, golgi, carrier)])
    deliver = flow(source=carrier, target=surface, rate=transit * carrier, publish_total=True)


enzyme, golgi, carrier = states = tuple(cell.stock(cytosol, name, U) for name in (
    "active_perinuclear_zdhhc19", "golgi_prenyl_rras_gtp", "vesicular_palmitoyl_rras_gtp",
))
parts: tuple[Component, ...] = (
    RasDelivery(enzyme=enzyme, golgi=golgi, carrier=carrier, surface=active,
                donor=acyl_c, released=coa),
    synthesis(enzyme, 0 * U / T, source="Conditional DHHC19 supply."),
    degradation(enzyme, 0.1 / T, source="Borrow DHHC15 membrane lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
