"""R-HSA-9861640 product R-HSA-9861692 identifies P14618-1 as
M2. Use a conditional M2 cohort, independent of PKM1 and PKLR.
PMID 34383978 supports inhibition without reduced abundance in
cultured cells. Test complete inhibition during the tagging pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_ctlh_ldha import tag_client
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pyruvate import pep, pyruvate, adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class M2Transfer(Component):
    source = (
        "Select active tetramer sites under permissive fructose "
        "bisphosphate. Assume inhibition confined to each tagged site. "
        "Borrow PKLR unit ADP midpoint and 0.3 U/T at unit inputs. "
        "Ignore other nucleotides and buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    energy: Stock = reads_amount(U)
    transfer = parameter(0.6 / (U * T), nonnegative=True)
    convert = cycle(rate=transfer * enzyme * donor * acceptor / (1 * U + acceptor),
                    per_cycle=[move(1, donor, product), move(1, acceptor, energy)],
                    publish_extent=True)


active = cell.stock(cytosol, "active_pkm2_sites", U)
tags, initial = tag_client("ctlh_pkm2", active)
parts: tuple[Component, ...] = (
    *tags, M2Transfer(enzyme=active, donor=pep, acceptor=adp_c, product=pyruvate, energy=atp_c),
    Access(pool=active).named("pkm2_site_access"),
    degradation(active, 0.05 / T, source="Borrow PKM1 free loss for closed M2 pulse."),
)
# Compare LDHA tagging versus pyruvate and ATP delivery as M2 rises.
# One site is one chain in each state, four Ub per completed chain.
start: dict[Stock, Quantity] = {**initial, active: 0 * U}
