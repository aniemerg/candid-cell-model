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
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LuminalPartition(Component):
    source = (
        "R-HSA-5696021, PMID 26555263 Fig 8 recombinant human ADPGK. "
        "Apparent Km and substrate Ki (mM) glucose 0.48 and 2.9, "
        "MgADP 0.56 and 9.1, competitive AMP Ki 0.50. Assume "
        "1 mM/U locally, MgADP approximated by luminal ADP with Mg "
        "buffered. Multiply separate response curves as a hypothesis. "
        "Synthetic scale retains equal initial AXER and kinase hazards "
        "at unit substrates and enzymes without AMP. Cap ADP at 1/T."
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
    km_glc = parameter(0.48 * U, within=(0.001, 1000))
    ki_glc = parameter(2.9 * U, within=(0.001, 1000))
    km_adp = parameter(0.56 * U, within=(0.001, 1000))
    ki_adp = parameter(9.1 * U, within=(0.001, 1000))
    ki_amp = parameter(0.50 * U, within=(0.001, 1000))
    _sugar = sugar / (km_glc + sugar + sugar * sugar / ki_glc)
    _nucleotide = donor / (km_adp * (1 + amp / ki_amp) + donor + donor * donor / ki_adp)
    _reference = ((1.48 + 1 / 2.9) * (1.56 + 1 / 9.1)) * U * U
    phosphorylate = cycle(
        rate=activity * kinase * _reference * _sugar * _nucleotide,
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
# R-HSA-5696043 names a divalent on the enzyme. The loading itself is
# l11_adpgk_mg's, on the one free magnesium pool this cell has; the stock,
# its start and its turnover stay here. Only the loaded form phosphorylates.
loaded = cell.stock(cytosol, "er_adpgk_mg", U)
partition = LuminalPartition(kinase=loaded, carrier=axer, sugar=glucose, product=g6p,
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
    adpgk: 1 * U, axer: 1 * U, glucose: 1 * U, g6p: 0 * U, loaded: 0 * U,
    adp_er: 1 * U, amp_er: 0 * U, atp_er: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=axer).named("bl_l10_adpgk_axer_access"),
)

parts = (*parts, *shared_draws(adpgk))
