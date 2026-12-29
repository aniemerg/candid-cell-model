"""MAR01446. Compare MVK input and HMGCLL1 competition at matched
HMGCS1 substrate with or without an active AMPK pulse. One ATP becomes
ADP per HMGCR site transferred from active to phosphorylated. Track
the modified population over a short interval before phosphatase
recovery. Peptide-bound phosphate exits with degraded protein.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ampk import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_hmgcs1 import hmgcr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ReductasePhosphorylation(Component):
    source = (
        "PMID 2369897 rat liver AMPK-dependent inactivation, homologous "
        "human Ser872. Assume complete inhibition and competence of shared "
        "alpha1 beta1 gamma2 complexes. Assume 1 U ATP and ER target "
        "midpoints, 1/T turnover matching HMGCR, Mg buffered."
    )
    kinase: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    modify = cycle(rate=turnover * kinase * target / (1 * U + target) * donor / (1 * U + donor),
                   per_cycle=[move(1, target, inhibited), move(1, donor, spent)], publish_extent=True)


modified = cell.stock(cytosol, "er_hmgcr_ps872", U)
route = ReductasePhosphorylation(kinase=active, target=hmgcr, inhibited=modified,
                                 donor=atp_c, spent=adp_c)
parts: tuple[Component, ...] = (
    route, Access(pool=hmgcr).named("active_hmgcr_access"),
    degradation(modified, 0.05 / T, source="Assume same 20 T mean lifetime as unmodified HMGCR."),
)
start: dict[Stock, Quantity] = {modified: 0 * U}
