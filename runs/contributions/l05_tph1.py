"""P17752 RHEA:16709. PMID 19816759 Table 1, human catalytic
domain cTPH1. Apparent Trp Km 22.8 and Ki 72 micromolar, BH4 Km
315 and oxygen Km 109 micromolar. Assume local 100 micromolar/U
for each, matching TPH2's Trp convention. Approximate independent
cofactor occupancy and nonproductive second Trp binding. Transfer
to peripheral iron-loaded sites provisionally. Separate apparent
turnovers in min^-1 do not set T.

Compare 5-HTP supply to DDC and WARS1 charging at fixed peripheral
TPH1 with varied tryptophan. Count one Trp, one oxygen and one BH4
per 5-HTP. Pass the pterin carbinolamine to PCBD1. No neuronal
TPH2 coexpression required.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l10_tph2 import trp, bh4, oxygen, htp, carbinolamine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeripheralHydroxylation(Component):
    source = __doc__
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)  # Borrow TPH2 scale.
    _trp = substrate / (0.228 * U + substrate + substrate * substrate / (0.72 * U))
    hydroxylate = cycle(
        rate=turnover * sites * _trp * cofactor / (3.15 * U + cofactor) * oxygen / (1.09 * U + oxygen),
        per_cycle=[move(1, substrate, product), move(1, cofactor, spent), spend(1, oxygen)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_tph1", U)
parts: tuple[Component, ...] = (
    PeripheralHydroxylation(sites=active, substrate=trp, cofactor=bh4, oxygen=oxygen, product=htp,
                            spent=carbinolamine),
    synthesis(active, 0 * U / T, source="Optional peripheral TPH1 input."),
    degradation(active, 0.1 / T, source="Borrow TPH2 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
