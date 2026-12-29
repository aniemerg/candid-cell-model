"""P13385 PMID 23022962, membrane CRIPTO facilitates WNT3A
binding to LRP6. Compare WNT3A capture, NOTUM access and downstream
Axin retention with equal LRP6. Count one LRP6 and CRIPTO in the
precomplex. Assume rapid CRIPTO return on ligand capture, leaving
the same WNT3A:FZD:LRP6 state as basal binding. No response to
soluble CRIPTO assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_lgr6 import receptor, engaged, outside, pulse
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CriptoPresentation(Component):
    source = (
        "Assume one competent GPI-anchored CRIPTO per free receptor, "
        "1 T association at unit input and 2 T residence. Assume "
        "twice basal capture while bound. FZD availability implicit "
        "as in l03_lgr6. Closed surface cohort over the pulse."
    )
    helper: Stock = reads_amount(U)
    lrp: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    enhancement = parameter(2, nonnegative=True)
    present = cycle(rate=binding * helper * lrp,
                    per_cycle=[move(1, lrp, complexed), spend(1, helper)])
    escape = cycle(rate=release * complexed, per_cycle=[move(1, complexed, lrp), form(1, helper)])
    capture = cycle(rate=enhancement * pulse.basal * ligand * complexed,
                    per_cycle=[move(1, complexed, occupied), spend(1, ligand), form(1, helper)],
                    publish_extent=True)


free = cell.stock(cytosol, "surface_cripto", U)
bound = cell.stock(cytosol, "surface_cripto_lrp6", U)
parts: tuple[Component, ...] = (
    CriptoPresentation(helper=free, lrp=receptor, complexed=bound, ligand=outside, occupied=engaged),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
