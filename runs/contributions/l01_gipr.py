"""Reversible ligand occupancy in a receptor-positive cell.

Supply ligand and receptor alongside the l12_adrb2 Gs cohort. Count the
occupied state once each for receptor and ligand. Exchange competes for
the same heterotrimer as ADRB1, with GTP hydrolysis and cAMP output
retained in their existing owners. Ignore internalization over the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_adrb2 import active, trimer
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GIPROccupancy(Component):
    source = (
        "P48546 GO:0016519. Human GIP-bound GIPR-Gs cryo-EM, eLife 68719. "
        "Assume one ligand per active receptor, 1 T binding at unit "
        "ligand and 2 T residence. Borrow ADRB1 unit-input exchange "
        "rate of 1/T. No relative potency inferred."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * receptor * ligand,
                 per_cycle=[spend(1, receptor), spend(1, ligand), form(1, occupied)])
    unbind = cycle(rate=escape * occupied,
                   per_cycle=[spend(1, occupied), form(1, ligand), form(1, receptor)])
    exchange = cycle(rate=activity * occupied * resting * donor,
                     per_cycle=[move(1, resting, signal), form(1, partner), move(1, donor, released)],
                     publish_extent=True)


ligand = cell.stock(cytosol, "external_gipr_ligand", U)
receptor = cell.stock(cytosol, "surface_gipr", U)
occupied = cell.stock(cytosol, "occupied_gipr", U)
response = GIPROccupancy(ligand=ligand, receptor=receptor, occupied=occupied,
                          resting=trimer, signal=active, partner=partner, donor=gtp, released=gdp)
parts: tuple[Component, ...] = (response,)
start: dict[Stock, Quantity] = {ligand: 0 * U, receptor: 0 * U, occupied: 0 * U}
