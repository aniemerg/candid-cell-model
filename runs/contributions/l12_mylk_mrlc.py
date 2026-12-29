"""R-HSA-5668978, PMIDs 3839510 and 3079756. Transfer ordered
MRLC modification to nonmuscle IIA. Use one exposed MYH9 head
equivalent with one MYL6 and one MYL12B already assembled. S20
then T19 correspond to mature S19 and T18. PMC2185581 supports
MLCK regulation in nonmuscle cells. Select the existing competent
MYLK cohort with smooth dimer inputs off, retaining its supply,
loss and rapid calcium/CaM gate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.contributions.l01_s100p import tail
from runs.contributions.l02_mypt1 import active
from runs.contributions.l03_mylk import enzyme, calcium, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NonmuscleActivation(Component):
    source = (
        "Assume tail-exposed units carry unmarked RLC. Partition "
        "activated units from S100P and LIMCH1 capture until reset. "
        "Borrow smooth MLCK 1 T unit transfer with saturating Ca, "
        "assume fourfold slower second transfer. MYPT1 targets "
        "PP1 beta/delta at 1/T per unit. Assume either S20-marked "
        "form cycles once per T at unit ATP and abundant F-actin."
    )
    kinase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    first = parameter(1 / (U * U * T), nonnegative=True)
    second = parameter(0.25 / (U * U * T), nonnegative=True)
    editing = parameter(1 / (U * T), nonnegative=True)
    cycling = parameter(1 / (U * T), nonnegative=True)
    _active = kinase * ca / (1 * U + ca)
    serine = cycle(rate=first * _active * plain * atp,
                   per_cycle=[move(1, plain, single), move(1, atp, adp)])
    threonine = cycle(rate=second * _active * single * atp,
                      per_cycle=[move(1, single, double), move(1, atp, adp)])
    erase_t = cycle(rate=editing * phosphatase * double,
                    per_cycle=[move(1, double, single), form(1, pi)])
    erase_s = cycle(rate=editing * phosphatase * single,
                    per_cycle=[move(1, single, plain), form(1, pi)])
    work = cycle(rate=cycling * (single + double) * atp * tracks / (1 * U + tracks),
                 per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True)


single, double = (cell.stock(cytosol, key, U) for key in (
    "myh9_myl6_myl12b_ps20", "myh9_myl6_myl12b_pt19_ps20",
))
parts: tuple[Component, ...] = (
    NonmuscleActivation(kinase=enzyme, phosphatase=active, ca=calcium, plain=tail, single=single,
                        double=double, tracks=filament, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=single).named("myh9_myl12b_ps20_access"),
)
# Compare S100P capture and ATP use at fixed MYH9 across MYPT1 inputs.
# Bound phosphate is single plus twice double. Each retains one head.
start: dict[Stock, Quantity] = {single: 0 * U, double: 0 * U}
