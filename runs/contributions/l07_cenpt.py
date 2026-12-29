"""Q96BT3. Mitotic CDK1 resolves CENP-T presentation after CENP-M.

PMID 28012276, human reconstitution. One S201-dependent MIS12 dock
and two direct NDC80 contacts via T11 and T85. Choose S201 first
for bookkeeping. Assume either threonine can follow and delay access
to the existing two-site l12_spc24 route until both are marked. The
separate CENP-C dock already entered the ledger on exposure.

At fixed exposed scaffold and NDC80 compare varying cyclin B-CDK1.
Count one CENP-T through unmarked, S201, singly threonine-marked,
presented and NDC80-bound states. Three ADP per fully marked scaffold.
No dephosphorylation or new scaffold supply within this mitotic window.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_gravin import pair, atp_c, adp_c
from runs.contributions.l01_knl import sites
from runs.contributions.l07_cenpm import exposed, presented
from runs.contributions.l07_mis18 import renewal
from runs.nuclear_inventory import cell, nucleus


class CenptPhosphorylation(Component):
    source = "Assume equal gravin-like 1/(U² T) per accessible site after envelope breakdown."
    kinase: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    serine: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    mis12: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    _rate = transfer * kinase * donor * renewal.mitotic
    prime = cycle(rate=_rate * exposed,
                  per_cycle=[move(1, exposed, serine), move(1, donor, spent), form(1, mis12)],
                  publish_extent=True)
    first = cycle(rate=2 * _rate * serine, per_cycle=[move(1, serine, single), move(1, donor, spent)])
    second = cycle(rate=_rate * single, per_cycle=[move(1, single, complete), move(1, donor, spent)],
                   publish_extent=True)


serine = cell.stock(nucleus, "cenpt_ps201", U)
single = cell.stock(nucleus, "cenpt_ps201_one_pthr", U)
parts: tuple[Component, ...] = (
    CenptPhosphorylation(kinase=pair, exposed=exposed, serine=serine, single=single,
                         complete=presented, mis12=sites, donor=atp_c, spent=adp_c),
)
start: dict[Stock, Quantity] = {serine: 0 * U, single: 0 * U}
