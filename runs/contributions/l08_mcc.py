"""An early, RAB5-positive cohort matures into peripheral late endosomes.

CPX-8166 Description (ECO:0005546, paralogy) motivates the MON1B/CCZ1B/
C18orf8 variant. The roster's (0) multiplicities are unknown. PMID 32391792
reconstituted stimulation of exchange by membrane-bound Rab5 using yeast
and metazoan proteins. Borrow dependence, not paralog specificity or rates.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_kif3 import peripheral
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RabConversion(Component):
    source = (
        "Assume early membrane U proxies accessible RAB5-GTP. PI3P recruitment "
        "is included in active membrane GEF supply. Reuse a finite RAB7A pool "
        "with buffered free guanine nucleotides and effective intrinsic plus GAP "
        "hydrolysis. No net synthesis of RAB7 during this redistribution pulse."
    )
    gef: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    # With initial 0.5 U GEF and 1 U early, exchange hazard 0.5/T
    # exceeds reset until early membrane falls below 0.5 U. Synthetic.
    activity = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    progression = parameter(1 / (U * T), nonnegative=True)
    activate = flow(source=gdp, target=gtp, rate=activity * gef * early * gdp)
    reset = flow(source=gtp, target=gdp, rate=hydrolysis * gtp)
    # RAB7 licenses conversion without being consumed. The resulting
    # organelles can move inward via existing dynein and outward via KIF3.
    mature = flow(source=early, target=late, rate=progression * gtp * early, publish_total=True)


mcc = cell.stock(cytosol, "endosomal_mon1b_ccz1b_c18orf8", U)
early = cell.stock(cytosol, "rab5_positive_endosomes", U)
gdp = cell.stock(cytosol, "rab7a_gdp", U)
gtp = cell.stock(cytosol, "rab7a_gtp", U)
conversion = RabConversion(gef=mcc, early=early, gdp=gdp, gtp=gtp, late=peripheral)
supply = synthesis(mcc, 0.05 * U / T, source="Assume net active assembly balances loss at 0.5 U.")
loss = degradation(mcc, 0.1 / T, source="Illustrative 10 T mean lifetime longer than maturation.")
parts: tuple[Component, ...] = (
    supply, loss, conversion,
    # Retirement and release back to the soluble MON1B trimer
    # (l11b_mcc_assembly) both draw on the endosomal pool. The
    # conversion only reads it, keeping the GEF.
    Access(pool=mcc).named("endosomal_mcc_access"),
)
# Additional positional pulse. Early + central + peripheral conserves 2 U.
start: dict[Stock, Quantity] = {mcc: 0.5 * U, early: 1 * U, gdp: 1 * U, gtp: 0 * U}
