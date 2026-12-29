"""Histidine acetylation competes with both CARNS1 branches.

Q8N8M0 RHEA:24596. PMID 40595645 identifies human cytosolic NAT16.
For the reference enzyme use UniProt's apparent Km of 215 µM for
L-histidine and 19.8 µM for acetyl-CoA. A local illustrative scale
of 100 µM per U yields 2.15 U and 0.198 U. Ignore proton buffering
costs. Track N-alpha-acetylhistidine separately from protein residues.

At fixed histidine input compare active and absent NAT16. Count
one histidine among free, acetylated, homocarnosine, carnosine and
anserine forms. Each acetylation releases one CoA into the shared
pool and removes donor available to NAA80. No renal transport inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import donor, coa
from runs.contributions.l11_carns1 import his
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HistidineAcetylation(Component):
    source = "PMID 40595645. Assume separable saturation with limiting turnover 1/T like CARNS1."
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transfer = cycle(
        rate=turnover * active * (substrate / (2.15 * U + substrate)) * (acetyl / (0.198 * U + acetyl)),
        per_cycle=[move(1, substrate, product), move(1, acetyl, carrier)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_nat16", U)
product = cell.stock(cytosol, "n_alpha_acetylhistidine", U)
parts: tuple[Component, ...] = (
    synthesis(active, 0.1 * U / T, source="Assume effective replacement at 1 U."),
    degradation(active, 0.1 / T, source="Borrow CARNMT1 10 T lifetime."),
    HistidineAcetylation(active=active, substrate=his, product=product, acetyl=donor, carrier=coa),
)
start: dict[Stock, Quantity] = {active: 1 * U, product: 0 * U}
