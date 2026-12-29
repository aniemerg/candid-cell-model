"""MAR08803 RHEA:11857. Supply an explicit soluble nuclear pulse.
Keep ER MINPP1 product separate. At equal ATP compare delivery to
IPPK versus reverse ITPK1. Each ring gains one ATP phosphate, and
the two pentakisphosphate consumers retain that ring.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_ipmk import enzyme
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_itpk1 import five
from runs.nuclear_inventory import cell, nucleus


class NuclearIpFourKinase(Component):
    source = (
        "Q8NFU5 PMID 16293229 recombinant human IPMK converts Ins1456P4 "
        "to Ins13456P5. Substrate numbering for the abstract's apparent "
        "Km is ambiguous. Assume 0.25/(U² T), below the preferred "
        "Ins1346P4 5-kinase scale of l10_itpk1_branch. Rapid ATP, ADP "
        "and IP5 pore exchange, dilute soluble and lipid substrates, "
        "buffered Mg and protons."
    )
    sites: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    add_three = cycle(rate=activity * sites * four * donor,
                      per_cycle=[move(1, four, five), move(1, donor, spent)], publish_extent=True)


four = cell.stock(nucleus, "inositol_1456_tetrakisphosphate", U)
route = NuclearIpFourKinase(sites=enzyme, four=four, five=five, donor=atp_c, spent=adp_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {four: 0 * U}
