"""KSR1-bound MEK2 and free MEK2 have different roles.

OPM-Q8IVT5-P36507, PMID 19541618 supports KSR1 binding both MEKs.
Use BRAF as catalyst on a separate substrate (doi:10.1038/nature25478).
Supply inactive MEK2 in place of an equal part of the initial active
MEK2 pulse. Compare ERK2 delivery to gene-body UBTF at fixed KSR1
and BRAF. Count free, scaffolded and active MEK2, with active loss
in l05_mek2_ubtf. The existing optional active supply remains off.

Follow l05_ksr2 equal-affinity approximation. For MEK1 substrate add
only the incremental BRAF availability when one more scaffold joins.
For MEK2 substrate resolve the KSR1 fraction among all loaded scaffolds,
leaving KSR2-driven MEK2 activity unspecified. Assume low substrate
occupancy. Two ATP transfers per completed activation, neither BRAF
nor the allosteric partner consumed.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, reads_amount, spend
from runs.contributions.l05_ksr2 import held
from runs.contributions.l05_mek2_ubtf import mek2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l11_ksr1 import bound, braf, substrate, mek1, ksr1, relay, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MekTwoRelay(Component):
    source = "Borrow l11_ksr1 association 1/(U T), release 1/T and catalytic scale 1/(U² T)."
    scaffold: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    free1: Stock = reads_amount(U)
    free2: Stock = reads_amount(U)
    product1: Stock = reads_amount(U)
    product2: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bind = cycle(rate=relay.association * scaffold * free2,
                 per_cycle=[move(1, scaffold, second), spend(1, free2)])
    detach = cycle(rate=relay.release * second,
                   per_cycle=[move(1, second, scaffold), form(1, free2)])
    _base = 1 * U + first + other
    _capacity = relay.activity * kinase * atp / (_base + second)
    augment = cycle(rate=_capacity * free1 * second * (1 * U / _base),
                    per_cycle=[move(1, free1, product1), move(2, atp, adp)])
    activate = cycle(rate=_capacity * free2 * (first + second),
                     per_cycle=[move(1, free2, product2), move(2, atp, adp)], publish_extent=True)


free = cell.stock(cytosol, "inactive_mek2", U)
paired = cell.stock(cytosol, "ksr1_mek2", U)
parts: tuple[Component, ...] = (
    MekTwoRelay(scaffold=ksr1, first=bound, second=paired, other=held, kinase=braf,
                free1=substrate, free2=free, product1=mek1, product2=mek2, atp=atp_c, adp=adp_c),
    RemodelerAccess(pool=free).named("inactive_mek2_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, paired: 0 * U}
