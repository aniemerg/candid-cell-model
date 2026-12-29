"""Finite extracellular urokinase activity and vitronectin accessibility.

P00749 supports plasminogen cleavage to two-chain plasmin. PMID
2467912 and PMC2120994 support matrix PAI-1 binding and relief of
vitronectin masking by urokinase. Test competing inhibitor capture
on the l02_vtn surface. Compare plasmin formation and integrin
occupancy at fixed active urokinase and varied PAI-1.

Count one plasminogen equivalent per product, one PAI-1 and one
urokinase in the trapped complex. Each encounter with occupied
vitronectin returns the same matrix site. No downstream fibrin
substrates, receptor uptake or physical tissue response modeled.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_vtn import active, masked, vtn
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixCapture(Component):
    source = (
        "Assume irreversible 1:1 trapping and prompt complex release "
        "with equal 1 T unit encounters for free and surface PAI-1. "
        "Borrow unit dilute hydrolysis scale, buffer water and count "
        "the two linked chains as one molecule."
    )
    enzyme: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    masked: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    trapped: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    trap = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    inhibit = cycle(rate=trap * enzyme * inhibitor,
                    per_cycle=[move(1, enzyme, trapped), spend(1, inhibitor)])
    unmask = cycle(rate=trap * enzyme * masked,
                   per_cycle=[move(1, enzyme, trapped), move(1, masked, site)])
    cleave = flow(source=precursor, target=product,
                  rate=activity * enzyme * precursor, publish_total=True)


enzyme, trapped, precursor, product = states = tuple(cell.stock(cytosol, name, U) for name in (
    "matrix_active_plau", "matrix_plau_serpine1", "matrix_plasminogen", "matrix_plasmin",
))
parts: tuple[Component, ...] = (
    MatrixCapture(enzyme=enzyme, inhibitor=active, masked=masked, site=vtn,
                  trapped=trapped, precursor=precursor, product=product),
    Access(pool=active).named("matrix_pai1_access"),
    Access(pool=masked).named("matrix_masked_access"),
    Access(pool=enzyme).named("matrix_plau_access"),
    synthesis(enzyme, 0 * U / T, source="Optional active extracellular pulse."),
    degradation(enzyme, 0.1 / T, source="Assume free residence at PAI-1 contact scale."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
