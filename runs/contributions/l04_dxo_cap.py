"""R-HSA-9935319. Mammalian cap surveillance (Jiao et al., Mol Cell
2013) motivates competition before N7 methylation. Follow the existing
A-first RNGTT product. DXO removes the whole GpppA dinucleotide, so
one fewer intact template can reach CMTR1 and cap-dependent export.
The remainder carries a 5' monophosphate. Separate it from NAD-derived
bodies to retain both balances. No methyl donor or NAD release here.

Assume 10% accessible at any instant during normal rapid handoff and
a 2/T shared access ceiling. Borrow the deNADding low-occupancy rate
for accessible caps, without inferring equal measured specificity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions import l01_rnmt as writer, l04_dxo as surveillance
from runs.nuclear_inventory import cell, nucleus


class UnmethylatedCapRemoval(Component):
    source = "R-HSA-9935319. Water and active-site metal buffered."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    exposed = parameter(0.1, within=(0, 1))
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    remove = cycle(
        rate=surveillance.route.activity * exposed * enzyme * substrate,
        per_cycle=[move(1, substrate, residual), form(1, cap)], publish_extent=True,
    )


residual = cell.stock(nucleus, "dxo_uncapped_first_a_body", U)
cap = cell.stock(nucleus, "released_gpppa", U)
parts: tuple[Component, ...] = (
    UnmethylatedCapRemoval(enzyme=surveillance.active, substrate=writer.precursor,
                           residual=residual, cap=cap),
)
start: dict[Stock, Quantity] = {residual: 0 * U, cap: 0 * U}
