"""At fixed NOTCH1 message and EOGT supply vary accessible TM2D3.
Follow surface presentation and Jagged capture. Each occupied state
holds one NOTCH1 and one TM2D3, modified cargo retains its GlcNAc
until glycoforms merge at surface as in l02_eogt.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_eogt import new, marked, surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class NotchPresentation(Component):
    source = (
        "Q9BRN9 PMID 38016980 mammalian TM2D3 association with NOTCH1 "
        "and enhanced surface presentation. Model as faster forward "
        "transit of a 1:1 complex with rapid TM2D3 return. Neither the "
        "compartment of association nor the kinetic cause is established. "
        "Assume equal glycoform capture at 1/(U T) as for EOGT at "
        "unit donor, and 1 T transit versus 2 T basal. Ligand response "
        "and proteolysis remain downstream."
    )
    helper: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * helper * precursor,
                    per_cycle=[move(1, precursor, occupied), spend(1, helper)])
    expose = cycle(rate=transit * occupied, per_cycle=[move(1, occupied, surface), form(1, helper)],
                   publish_extent=True)


free, plain, modified = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_tm2d3", "tm2d3_notch1", "tm2d3_notch1_o_glcnac",
))
parts: tuple[Component, ...] = (
    NotchPresentation(helper=free, precursor=new, occupied=plain, surface=surface).named("tm2d3_plain"),
    NotchPresentation(helper=free, precursor=marked, occupied=modified, surface=surface).named("tm2d3_marked"),
    Access(pool=marked).named("notch1_glcnac_access"),
    Access(pool=free).named("tm2d3_access"),
    synthesis(free, 0 * U / T, source="Optional TM2D3 pulse."),
    degradation(free, 0.1 / T, source="Borrow EOGT free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
