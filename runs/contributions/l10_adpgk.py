"""ER lumen cohort indexed under cytosol following l02_uggt2.

Q9BRR6 GO:0043843 and GO:0005789. Tagged ADPGK immunogold localization
in HEK cells (PMCID PMC6776650 Fig 1b) motivates the luminal orientation.
PMID 22219026 supports glucose + ADP -> glucose 6-phosphate + AMP.
Keep luminal adenylates separate. PMID 30154480, heterologous SLC35B1
transport and human cells, supports ATP/ADP antiport. Assume net 1:1
exchange only toward ATP import. Compare glucose pulses by following
ADP returned to the cytosol and hence available to l10_exchange.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LuminalPartition(Component):
    source = (
        "Forward pulse before further ER ATP use or glucose 6-phosphate clearance. "
        "Assume equal initial hazards at 1 U substrates and enzymes, limited "
        "to one luminal ADP pool per T. Mg and proton activities buffered."
    )
    kinase: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    exchange = parameter(0.5 / (U * U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(donor, capacity=ceiling * donor, grant=proportional)
    phosphorylate = cycle(
        rate=activity * kinase * donor * sugar,
        per_cycle=[spend(1, sugar), spend(1, donor), form(1, product), form(1, amp)],
        publish_extent=True,
    )
    swap = cycle(
        rate=exchange * carrier * donor * atp,
        per_cycle=[spend(1, atp), spend(1, donor), form(1, imported), form(1, returned)],
        publish_extent=True,
    )


adpgk, axer, glucose, g6p, adp_er, amp_er, atp_er = (
    cell.stock(cytosol, "er_" + name, U)
    for name in ("adpgk", "axer", "glucose", "glucose_6_phosphate", "adp", "amp", "atp")
)
partition = LuminalPartition(kinase=adpgk, carrier=axer, sugar=glucose, product=g6p,
                             donor=adp_er, amp=amp_er, imported=atp_er, atp=atp_c, returned=adp_c)
parts: tuple[Component, ...] = (
    partition,
    *(part for enzyme in (adpgk, axer) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume maturation balances initial loss."),
        degradation(enzyme, 0.1 / T, source="Assume 10 T mean residence."),
    )),
)
# Synthetic initially ADP-only luminal cohort and finite glucose pulse.
start: dict[Stock, Quantity] = {
    adpgk: 1 * U, axer: 1 * U, glucose: 1 * U, g6p: 0 * U,
    adp_er: 1 * U, amp_er: 0 * U, atp_er: 0 * U,
}
