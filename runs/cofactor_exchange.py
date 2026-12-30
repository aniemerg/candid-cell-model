"""Reversible or retained noncovalent occupation of one catalytic equivalent.

The preexisting active quantity counts loaded sites, including at time zero.
New protein arrives without this ligand. Include bound enzyme in a balance of
total cofactor. The group stays with the enzyme during catalysis. Release on
retirement is idealized as immediate and quantitative, omitting chaperones
and salvage delays. Peptide fragments leave the modeled system. Other sites,
if present, are assumed already competent. This describes an effective step
and need not imply an experimentally isolable apoenzyme.
"""

from cellmodel import Component, Stock, T, U, cycle, form, move, parameter, reads_amount, spend


class LoadSite(Component):
    source = __doc__
    apo: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.1 / T, nonnegative=True)
    loss = parameter(0.05 / T, nonnegative=True)
    load = cycle(
        rate=association * apo * free,
        per_cycle=[move(1, apo, active), spend(1, free)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociation * active,
        per_cycle=[move(1, active, apo), form(1, free)],
        publish_extent=True,
    )
    retire = cycle(
        rate=loss * active,
        per_cycle=[spend(1, active), form(1, free)],
        publish_extent=True,
    )
