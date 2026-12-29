"""Regulate the existing METTL1-WDR4 pool before nuclear tRNA export.

OPM-P62753-Q9UBP6 misassigns RPS6 as the enzyme. PMID 15861136
reports Ser27 phosphorylation by PKB or p90 RSK under different
stimuli, loss of methylation activity and retained WDR4 association.
Use the existing AKT1 activity and a separate nuclear RSK pulse.
No catalytic role assigned to ribosomal S6.

At fixed G46 substrate and XPOT partners compare either kinase with
zero activity. Count METTL1 and WDR4 together across active and
inhibited forms, including ongoing active synthesis and retirement.
Each inhibited complex carries one phosphate. Follow METTL1 transfer,
XPOT occupancy and delivery to TRMT5 during a short pulse before reset.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l04_brf1_akt import nuclear_active as akt  # nuclear METTL1:WDR4 client
from runs.contributions.l05_mettl1 import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MethylaseInhibition(Component):
    source = (
        "Assume rapid ATP exchange and an effective nuclear shuttling "
        "fraction of AKT1 absorbed in its coefficient. Illustrative "
        "0.5/T at unit AKT and ATP versus 1/T at unit resident RSK "
        "and ATP. Protect inhibited complexes from loss. Allow 2/T "
        "access with active METTL1 turnover."
    )
    pkb: Stock = reads_amount(U)
    rsk: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    pkb_rate = parameter(0.5 / (U * U * T), nonnegative=True)
    rsk_rate = parameter(1 / (U * U * T), nonnegative=True)
    by_pkb = cycle(rate=pkb_rate * pkb * enzyme * atp,
                   per_cycle=[move(1, enzyme, inhibited), move(1, atp, adp)], publish_extent=True)
    by_rsk = cycle(rate=rsk_rate * rsk * enzyme * atp,
                   per_cycle=[move(1, enzyme, inhibited), move(1, atp, adp)], publish_extent=True)


rsk = cell.stock(nucleus, "active_p90_rsk", U)
inhibited = cell.stock(nucleus, "mettl1_ps27_wdr4", U)
reaction = MethylaseInhibition(pkb=akt, rsk=rsk, enzyme=active, inhibited=inhibited, atp=atp_c, adp=adp_c)
supply = synthesis(rsk, 0 * U / T, source="Optional arrival of active nuclear p90 RSK.")
loss = degradation(rsk, 0.1 / T, source="Borrow active AKT1 10 T lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {rsk: 0 * U, inhibited: 0 * U}
