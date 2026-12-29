"""Partition the existing active urokinase pool at surface PLAUR.

Q03405, PMID 1689240 supports surface recruitment. PMID 2161846
reports human U937 receptor-bound versus soluble uPA capture by
active PAI-1 with vitronectin fragments (4.5 and 7.9 million
M^-1 s^-1). Borrow only the ratio for free PAI-1. Assume matrix
masked sites contact soluble enzyme alone over this short window.

Vary preexisting GPI-linked receptor at fixed enzyme and inhibitor.
Compare plasmin production and vitronectin availability. Bound and
inhibited retain one receptor and one enzyme each. The latter holds
one inhibitor until later clearance, outside this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_plau import enzyme, precursor, product
from runs.contributions.l02_vtn import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceUrokinase(Component):
    source = (
        "Assume unit encounter and 2 T residence. Transfer soluble "
        "low-load rate of 1/(U T) to bound active enzyme, with buffered "
        "water. No second supply, intrinsic catalytic gain or zymogen input."
    )
    free: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    trap = parameter((4.5 / 7.9) / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=bind * free * receptor, per_cycle=[move(1, receptor, bound), spend(1, free)])
    leave = cycle(rate=off * bound, per_cycle=[move(1, bound, receptor), form(1, free)])
    inhibit = cycle(rate=trap * bound * inhibitor,
                    per_cycle=[move(1, bound, inhibited), spend(1, inhibitor)])
    cleave = flow(source=precursor, target=product, rate=activity * bound * precursor, publish_total=True)


surface, bound, inhibited = (cell.stock(cytosol, name, U) for name in
                             ("surface_plaur", "plaur_plau", "plaur_plau_serpine1"))
parts: tuple[Component, ...] = (
    Access(pool=precursor).named("plasminogen_access"),
    Access(pool=bound).named("plaur_plau_access"),
    SurfaceUrokinase(free=enzyme, receptor=surface, bound=bound, inhibitor=active,
                     inhibited=inhibited, precursor=precursor, product=product),
)
start: dict[Stock, Quantity] = {surface: 0 * U, bound: 0 * U, inhibited: 0 * U}
