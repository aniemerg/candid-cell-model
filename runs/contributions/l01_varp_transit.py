"""KIF5A recruitment to the closed VARP–VAMP7 carrier.

Burgo et al. PMID 22705394 connect VARP and KIF5A to centrifugal
TI-VAMP traffic. Assume a mobile subset represented by the existing
closed pool (PMID 23104059), permissive tracks and Rab21 activation.
Stop at peripheral arrival before SNARE pairing or exocytosis.

Compare GABA receptor delivery at fixed motor and increasing ready
VAMP7 with VARP present. Count one VAMP7 in transit and at destination,
one VARP and one KIF5A dimer only in transit in addition to prior pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_kif5a import motor, atp_c, adp_c, phosphate_c
from runs.contributions.l09_ankrd27 import closed, gef
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Outward(Component):
    source = (
        "Borrow KIF5A unit loading and one effective ATP step in 1 T "
        "at unit ATP. Assume arrival releases both partners for reuse."
    )
    clamp: Stock = reads_amount(U)
    kinesin: Stock = reads_amount(U)
    traveling: Stock = reads_amount(U)
    peripheral: Stock = reads_amount(U)
    varp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    load = parameter(1 / (U * T), nonnegative=True)
    step = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=load * clamp * kinesin,
                    per_cycle=[move(1, clamp, traveling), spend(1, kinesin)])
    arrive = cycle(rate=step * traveling * atp,
                   per_cycle=[move(1, traveling, peripheral), form(1, kinesin),
                              form(1, varp), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)


carrier = cell.stock(cytosol, "kif5a_varp_vamp7", U)
peripheral = cell.stock(cytosol, "peripheral_unpaired_vamp7", U)
parts: tuple[Component, ...] = (
    Outward(clamp=closed, kinesin=motor, traveling=carrier, peripheral=peripheral,
            varp=gef, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=closed).named("varp_vamp7_access"),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, peripheral: 0 * U}
