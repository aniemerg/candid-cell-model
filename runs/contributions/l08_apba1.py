"""Optional dendritic pulse, distinct from the epithelial Kir2.3 example.

Q02410 APBA1 row 364320. PMID 10846156 links the KIF17 tail to Mint1
within an NR2B/CASK/mLin-7 assembly. PMID 12514209 in hippocampal neurons
supports dendritic delivery and dissociation before synaptic localization.
Assume the LIN7A variant (R03 CPX-7744) and count one effective scaffold
per vesicle. Distal delivery does not imply channel insertion or activity.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l08_lin7a import vacant
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DendriticCargo(Component):
    source = (
        "Assume a conserved vesicle pulse and rapid motor reuse. Borrow "
        "LIN7 capture and release scales and l08_kif3 pooled one ATP "
        "equivalent per trip. Unloading absorbs distal dissociation and "
        "scaffold return. Track length, phosphorylation and Pi implicit."
    )
    scaffold: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    access_rate = parameter(2 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    movement = parameter(1 / (U * U * T), nonnegative=True)
    access = share(scaffold, capacity=access_rate * scaffold, grant=proportional)
    attach = cycle(
        rate=capture * scaffold * cargo,
        per_cycle=[spend(1, cargo), spend(1, scaffold), form(1, bound)],
    )
    detach = cycle(
        rate=off * bound,
        per_cycle=[spend(1, bound), form(1, cargo), form(1, scaffold)],
    )
    deliver = cycle(
        rate=movement * bound * motor * atp,
        per_cycle=[move(1, bound, distal), form(1, scaffold), move(1, atp, adp)],
        publish_extent=True,
    )


motor = cell.stock(cytosol, "active_dendritic_kif17", U)
cargo = cell.stock(cytosol, "available_nr2b_vesicles", U)
bound = cell.stock(cytosol, "mint1_bound_nr2b_vesicles", U)
distal = cell.stock(cytosol, "delivered_dendritic_nr2b", U)
delivery = DendriticCargo(scaffold=vacant, cargo=cargo, bound=bound, distal=distal,
                          motor=motor, atp=atp_c, adp=adp_c)
supply = synthesis(motor, 0 * U / T, source="Pulse without continued motor synthesis.")
loss = degradation(motor, 0.02 / T, source="Borrow l08_kif3 effective 50 T lifetime.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (delivery, supply, loss,
    SharedDraw(pool=motor).named("cytosol_active_dendritic_kif17_shared_draw"))
# Seed e.g. 1 U each of cargo, motor, l08_lin7b.core and l08_lin7a.lin.
# Count bound once in each of the cargo, Mint1-core and LIN7A balances.
start: dict[Stock, Quantity] = {cargo: 0 * U, bound: 0 * U, motor: 0 * U, distal: 0 * U}
