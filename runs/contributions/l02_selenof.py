"""O60613, PMID 24415556. Human SELENOF formed heterodimers
and enhanced transfer by both UGGT paralogs in vitro. Restrict
to mature luminal protein. No disulfide transfer assigned. Use
twofold activity at fixed free substrate as an illustrative contrast.
This ratio and the response of individual clients are unknown.

At fixed UGGT supply vary SELENOF and compare calnexin loading,
IGF1R delivery and further mannose removal. Each complex retains
one transferase and one helper, including receptor-held. Count one
UDP per glucose transfer, irrespective of subsequent re-entry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l02_uggt1 as igf, l02_uggt2 as second, l10_uggt1 as first
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pomgnt2 import CoreM3Step
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SelenofAssociation(ProteoglycanRetention):
    source = "Assume unit association and 2 T residence on either idle UGGT. Bound partners protected."


class EnhancedTransfer(CoreM3Step):
    source = "Assume 1/(U² T) versus 0.5/(U² T) for unpaired UGGT on the same dilute acceptor."


class AssistedReceptorPass(Component):
    source = "Match pro-IGF1R encounter and double transfer only after engagement."
    complexed: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    capture = parameter(1 / (U*T), nonnegative=True)
    transfer = parameter(1 / (U*T), nonnegative=True)
    bind = cycle(rate=capture * complexed * client,
                 per_cycle=[move(1, client, held), spend(1, complexed)])
    release = cycle(rate=transfer * held * donor,
                    per_cycle=[move(1, held, product), move(1, donor, spent), form(1, complexed)],
                    publish_extent=True)


helper, one, two, held = states = tuple(cell.stock(cytosol, "er_selenof_" + name, U)
    for name in ("free", "uggt1", "uggt2", "uggt1_igf1r"))
parts: tuple[Component, ...] = (
    *(SelenofAssociation(core=helper, partner=partner, bound=bound, off=0.5/T).named(label)
      for partner, bound, label in ((first.uggt1, one, "selenof1_pair"), (second.enzyme, two, "selenof2_pair"))),
    *(EnhancedTransfer(active=active, donor=first.donor, site=site, product=product,
                       released=first.udp).named(label)
      for active, site, product, label in ((one, first.returned, first.mono, "selenof_m8b"),
                                          (two, second.client, second.modified, "selenof_uggt2"))),
    AssistedReceptorPass(complexed=one, client=igf.chain, held=held, donor=first.donor,
                         product=igf.marked, spent=first.udp),
    *(Access(pool=stock).named("selenof_access_" + label) for label, stock in (
        ("free", helper), ("uggt1_pair", one), ("uggt2", second.enzyme),
        ("receptor", igf.chain), ("client", second.client),
    )),
    synthesis(helper, 0 * U/T, source="Optional mature SELENOF supply."),
    degradation(helper, 0.2/T, source="Borrow free UGGT lifetime 5 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
