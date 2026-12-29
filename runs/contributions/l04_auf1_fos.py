"""R-HSA-450434, PMID 10559216, PMCID PMC3589912.

Recombinant p37 AUF1 recognizes the FOS instability element. Model the
first dimer only, using a p37-like pulse of the existing free pool in
monomer units. Lump dimerization and capture. Assume mutually exclusive
occupancy with ZFP36L1 and a pause in new starts during commitment,
without terminating existing ribosomes or assuming obligatory decay.
Borrow 2/T capture at unit partners and 0.5/T release from AREBinding.
Compare matched FOS pulses with 0 and 1 U AUF1 for ZFP36L1 capture and
eIF4G availability. Count one message and two AUF1 per occupied complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_brf1_binding as fos, l05_auf1 as auf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FosDimer(Component):
    source = __doc__
    free: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    affinity = parameter(2 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = cycle(
        rate=affinity * free * free * message,
        per_cycle=[spend(2, free), spend(1, message), form(1, bound)],
        publish_extent=True,
    )
    release = cycle(
        rate=off * bound,
        per_cycle=[spend(1, bound), form(2, free), form(1, message)],
    )


bound = cell.stock(cytosol, "auf1_dimer_fos", U)
parts: tuple[Component, ...] = (
    FosDimer(free=auf.free, message=fos.message, bound=bound),
    auf.AUF1Access(pool=auf.free).named("auf1_free_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
