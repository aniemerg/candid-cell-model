"""Resolve the former INPP5E delivery term through PDE6D and ARL3.

Compare ciliary PI4P at matched PIP2 with one unit or zero available
carrier. Count cytosolic, carried, ciliary and ARL13B-bound INPP5E
against supply and ciliary retirement. Free + loaded + recycling carrier
is constant. Count ARL3-bound guanine nucleotides in the nucleotide
balance. This pulse ends before renewed ARL3 activation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_inpp5e import active
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class CiliaryDelivery(Component):
    source = (
        "R-HSA-5624956, PMID 29140789. Assume tight binding of mature "
        "farnesylated cargo, rapid boundary transit, ARL3-GTP displacement "
        "and hydrolysis-driven carrier recycling with return to cytosol. "
        "Lump GAP availability and buffer water. Assume 1 T per stage "
        "at unit inputs as for l01_arl13b. Exclude intraciliary IFT."
    )
    cargo: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    recycling: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    displacement = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * cargo * carrier,
                 per_cycle=[spend(1, cargo), spend(1, carrier), form(1, loaded)])
    deliver = cycle(
        rate=displacement * loaded * switch,
        per_cycle=[spend(1, loaded), spend(1, switch), form(1, delivered), form(1, recycling)],
        publish_extent=True,
    )
    recycle = cycle(rate=reset * recycling,
                    per_cycle=[spend(1, recycling), form(1, inactive), form(1, pi), form(1, carrier)])


cargo = cell.stock(cytosol, "farnesylated_inpp5e", U)
carrier = cell.stock(cytosol, "pde6d", U)
loaded = cell.stock(cytosol, "pde6d_inpp5e", U)
switch = cell.stock(cilium, "arl3_gtp", U)
recycling = cell.stock(cilium, "arl3_gtp_pde6d", U)
inactive = cell.stock(cilium, "arl3_gdp", U)
route = CiliaryDelivery(
    cargo=cargo, carrier=carrier, loaded=loaded, switch=switch, delivered=active,
    recycling=recycling, inactive=inactive, pi=phosphate_c,
).named("pde6d_ciliarydelivery")
parts: tuple[Component, ...] = (
    route,
    synthesis(cargo, 0.05 * U / T, source="Move prior effective INPP5E delivery upstream of sorting."),
)
start: dict[Stock, Quantity] = {
    cargo: 0 * U, carrier: 1 * U, loaded: 0 * U, switch: 1 * U, recycling: 0 * U, inactive: 0 * U,
}
