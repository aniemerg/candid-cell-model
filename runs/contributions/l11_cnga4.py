"""Olfactory ciliary calcium entry responds to cAMP clearance.

Compare PMCA demand during a cAMP pulse at fixed extracellular calcium
with variable PDE4C. Count two A2, one A4 and one B1b per pore, apart
from the rod B1a pool. Calcium gained equals bath loss for this flux.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CiliaryEntry(Component):
    source = (
        "Q8IV77 RHEA:29671. PMC5626357 stoichiometry. J Gen Physiol "
        "134:397 Fig 1 wild-type A2-A2-A4-B1b excised patches, cAMP "
        "half activation 7.3 micromolar, Hill 1.71 rounded to 2. Transfer "
        "to initial inward phase before CaM adaptation. Use PDE4C 1 µM/U "
        "and bulk cAMP as ciliary proxy with negligible ligand depletion. "
        "Assume stable short chain pulse and delivery of 1 U/T at one "
        "chain set. Borrow rod Ca permeability, omit monovalent currents."
    )
    alpha2: Stock = reads_amount(U)
    alpha4: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    delivery = parameter(0.25 / (U * U * U * T), nonnegative=True)
    half = parameter(7.3 * U, within=(0.001, 1000))
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _gate = ligand * ligand / (half * half + ligand * ligand)
    assemble = cycle(rate=delivery * alpha2 * alpha2 * alpha4 * beta,
                     per_cycle=[spend(2, alpha2), spend(1, alpha4), spend(1, beta), form(1, channel)],
                     publish_extent=True)
    enter = flow(source=external, target=internal, rate=permeability * channel * external * _gate,
                 publish_total=True)


a2, a4, b1b, channel = (
    cell.stock(cytosol, name, U) for name in (
        "available_cnga2", "available_cnga4", "available_cngb1b", "olfactory_cnga2_a4_b1b",
    )
)
parts: tuple[Component, ...] = (
    CiliaryEntry(alpha2=a2, alpha4=a4, beta=b1b, channel=channel, ligand=camp, external=bath, internal=calcium),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (a2, a4, b1b, channel)}
