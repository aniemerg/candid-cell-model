"""Q8TCI5. PMID 20643351 Fig 5G and supplementary pull-downs
support association of PIFO with Rab8 and KIF3A during ciliary
remodelling. Model finite residence with either partner. The data
do not establish transport direction, direct contacts or mutually
exclusive sites. Treat encounters as separate locations, assume
KIF3A in assembled kinesin-2 and follow GTP-Rab8A only.

Supply PIFO during a resorption pulse. Compare free motors for IFT
with PKD2 delivery at fixed Rab input. Count one PIFO per encounter,
one intact motor in motor_bound and one Rab with retained GTP in
rab_bound. Assume no stepping, hydrolysis or turnover during binding.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l08_kif3 import motor
from runs.contributions.l08_rabin8 import active
from runs.contributions.l12_cenexin3 import CiliaryRetention
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PifoAccess(Component):
    source = (
        "Borrow cenexin capture at 1/T with unit partner and residence "
        "of 2 T for both complexes. Assume equal access at unit partners."
    )
    free: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)


free = cell.stock(cytosol, "available_pifo", U)
motor_bound = cell.stock(cytosol, "pifo_kif3ab_kap3", U)
rab_bound = cell.stock(cytosol, "pifo_rab8a_gtp", U)
parts: tuple[Component, ...] = (
    PifoAccess(free=free),
    CiliaryRetention(sites=free, active=motor, retained=motor_bound).named("pifo_kinesin"),
    CiliaryRetention(sites=free, active=active, retained=rab_bound).named("pifo_rab8a"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, motor_bound, rab_bound)}
