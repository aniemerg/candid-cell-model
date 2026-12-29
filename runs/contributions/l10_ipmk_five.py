"""MAR06568. Follow Ins(1,3,4,5)P4 from ITPKB through INPP5A,
ITPK1 and IPMK to the shared IPPK substrate. Keep both IP4 isomers
separate. Net two ATP become ADP and one Pi is released per IP5.
Compare IP6 delivery with the optional direct ITPK1 shortcut disabled.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_inpp5a import active as inpp5a, ip3
from runs.contributions.l10_itpk1 import itpk1, ip4, five
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SolubleInositolRoute(Component):
    source = (
        "Q14642 INPP5A and Q13572 ITPK1. Select 6-kinase activity "
        "on Ins(1,3,4)P3. Borrow 1.2 U midpoint from l10_inpp5a, "
        "neglect feedback of trace IP4 on IP3 loss. PMID 16293229 "
        "human IPMK apparent Km 222 nM for Ins(1,3,4,6)P4 at "
        "assumed 1 µM/U. Assume 1/T and dilute ATP at 1 U reference."
    )
    phosphatase: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    add6 = parameter(1 / (U * U * T), nonnegative=True)
    add5 = parameter(1 / (U * T), nonnegative=True)
    remove = cycle(rate=release * phosphatase * precursor / (1.2 * U + precursor + signal),
                   per_cycle=[move(1, precursor, three), form(1, pi)], publish_extent=True)
    position6 = cycle(rate=add6 * first * three * atp,
                      per_cycle=[move(1, three, four), move(1, atp, adp)], publish_extent=True)
    # MAR06573 RHEA:17718 proposes 6-phosphorylation of IP3.
    # Keep this minor isomer branch switchable, assuming 5% of
    # primary turnover. PMID 16293229 reports human conversion
    # of Ins(1,4,5,6)P4 to IP5. Assume 1 U midpoints for both
    # alternatives and half-speed 3-kinase on the new isomer.
    # Each completed alternate route costs two ATP from IP3.
    minor = parameter(0.05, within=(0, 1))
    _sites = add5 * second * atp / (1 + four / (0.222 * U) + (signal + alternative) / (1 * U))
    initial6 = cycle(rate=minor * _sites * signal / (1 * U),
                     per_cycle=[move(1, signal, alternative), move(1, atp, adp)], publish_extent=True)
    position3 = cycle(rate=0.5 * _sites * alternative / (1 * U),
                      per_cycle=[move(1, alternative, product), move(1, atp, adp)], publish_extent=True)
    position5 = cycle(rate=_sites * four / (0.222 * U),
                      per_cycle=[move(1, four, product), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_ipmk", U)
three = cell.stock(cytosol, "inositol_134_trisphosphate", U)
four = cell.stock(cytosol, "inositol_1346_tetrakisphosphate", U)
alternative = cell.stock(cytosol, "inositol_1456_tetrakisphosphate", U)
parts: tuple[Component, ...] = (
    SolubleInositolRoute(phosphatase=inpp5a, first=itpk1, second=active, signal=ip3,
                         alternative=alternative,
                         precursor=ip4, three=three, four=four, product=five,
                         atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=ip4).named("inositol_1345_access"),
    synthesis(active, 0.01 * U / T, source="Assume 0.1 U soluble sites separate from nuclear IPMK."),
    degradation(active, 0.1 / T, source="Borrow ITPK1 mean lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0.1 * U, three: 0 * U, four: 0 * U, alternative: 0 * U}
