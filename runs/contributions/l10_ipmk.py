"""MAR08803 RHEA:11857. Supply an explicit soluble nuclear pulse.
Keep ER MINPP1 product separate. At equal ATP compare delivery to
IPPK versus reverse ITPK1. Each ring gains one ATP phosphate, and
the two pentakisphosphate consumers retain that ring.

For MAR08804 use the human order of phosphate addition. PLC
supplies Ins145P3, IPMK first adds 3 then 6, using two ATP per
completed pentakisphosphate. INPP5A can intercept the soluble
Ins1345P4 intermediate. Keep nuclear Ins1456P4 separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_ipmk import enzyme
from runs.contributions.l05_bdkrb2 import ip3
from runs.contributions.l12_itpkb import ip4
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


class SequentialIpmk(Component):
    source = (
        "Q8NFU5 PMIDs 12027805, 12223481 human IPMK supports 3 then "
        "6 phosphorylation of Ins145P3. PMID 16293229 supports lower "
        "efficiency than the Ins1346P4 substrate. Assume both steps "
        "match the dilute 0.25/(U² T) 1456 branch, no channeling, "
        "rapid pore exchange of Ins145P3 and Ins1345P4."
    )
    sites: Stock = reads_amount(U)
    tris: Stock = reads_amount(U)
    tetra: Stock = reads_amount(U)
    penta: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    rate = parameter(0.25 / (U * U * T), nonnegative=True)
    add_three = cycle(rate=rate * sites * tris * atp,
                      per_cycle=[move(1, tris, tetra), move(1, atp, adp)], publish_extent=True)
    add_six = cycle(rate=rate * sites * tetra * atp,
                    per_cycle=[move(1, tetra, penta), move(1, atp, adp)], publish_extent=True)


sequential = SequentialIpmk(sites=enzyme, tris=ip3, tetra=ip4, penta=five, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (route, sequential)
start: dict[Stock, Quantity] = {four: 0 * U}
