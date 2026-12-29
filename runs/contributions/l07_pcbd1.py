"""Regenerate BH4 from the shared aromatic hydroxylase coproduct.

P61457 RHEA:11920. PCBD1 removes water from the 4a-carbinolamine
produced by PAH, TPH2 and TH. Reuse the quinonoid 6,7-dihydrobiopterin
of AGMO. P09417 (QDPR, EC 1.5.1.34) uses NADH in the reductive
direction. Distinguish this short cycle from 7,8-BH2 salvage. Water
and protons buffered. Ignore spontaneous rearrangement over the pulse.
Only the cytosolic PCBD1 fraction is counted.

At equal initial BH4 compare reduced cofactor recovery with and
without PCBD1. QDPR still handles AGMO product. The three pterin
forms sum to initial input plus SPR production. Each QDPR turnover
returns one BH4 to PAH or the other consumers and exchanges one
NADH for NAD, competing with lactate formation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l05_spr import bh4, carbinolamine
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l11_agmo import oxidized
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PterinRecovery(Component):
    source = (
        "P61457 and P09417. Assume 1/T maximal turnover per competent "
        "site and independent 1 U half responses as for TPH2 cofactors."
    )
    dehydratase: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    hydroxylated: Stock = reads_amount(U)
    quinonoid: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    dehydration = parameter(1 / T, nonnegative=True)
    reduction = parameter(1 / T, nonnegative=True)
    dry = flow(source=hydroxylated, target=quinonoid,
               rate=dehydration * dehydratase * hydroxylated / (1 * U + hydroxylated), publish_total=True)
    recover = cycle(
        rate=reduction * reductase * (quinonoid / (1 * U + quinonoid)) * (donor / (1 * U + donor)),
        per_cycle=[move(1, quinonoid, reduced), move(1, donor, spent)], publish_extent=True,
    )


pcbd1 = cell.stock(cytosol, "active_pcbd1", U)
qdpr = cell.stock(cytosol, "active_qdpr", U)
parts: tuple[Component, ...] = (
    PterinRecovery(dehydratase=pcbd1, reductase=qdpr, hydroxylated=carbinolamine,
                   quinonoid=oxidized, reduced=bh4, donor=nadh, spent=nad),
)
for enzyme in (pcbd1, qdpr):
    parts += (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced cytosolic delivery at 1 U."),
        degradation(enzyme, 0.1 / T, source="Assume 10 T mean active lifetime."),
    )
start: dict[Stock, Quantity] = {pcbd1: 1 * U, qdpr: 1 * U}
