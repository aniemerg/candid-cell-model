"""Recycle returning IFT-A, IFT74/81 and dynein at the ciliary base.

Reactome R-HSA-5625424 and PMID 11285270 motivate a separate basal
phase. Return only the components counted on the joint retrograde
train. Kinesin is already recovered in l08_ift_tip and the axonemal
track remains in place. No extra motor or microtubule is produced.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import empty
from runs.contributions.l08_ift_return import basal
from runs.contributions.l08_ift_train import passenger
from runs.contributions.l12_cplane import available


class BasalIftDisassembly(Component):
    source = (
        "Assume one T residence as for TTC21A unloading. Inhibited "
        "dynein remains attached until release and is then available "
        "for another outward trip. No subunit loss while assembled."
    )
    train: Stock = reads_amount(U)
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    dynein: Stock = reads_amount(U)
    dissociation = parameter(1 / T, nonnegative=True)
    unload = cycle(rate=dissociation * train,
                   per_cycle=[spend(1, train), form(1, a), form(1, b), form(1, dynein)],
                   publish_extent=True)


# Vary this delay at equal distal cargo and follow IFT74/81 reuse.
# Include basal in each train constituent balance until unloading.
release = BasalIftDisassembly(train=basal, a=available, b=empty, dynein=passenger)
parts: tuple[Component, ...] = (release,)
start: dict[Stock, Quantity] = {}
