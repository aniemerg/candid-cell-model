"""Q53FZ2 RHEA:48340, PMID 11772874 supports activation
activity. Choose isobutyrate on the basis of UniProt substrate
preference by similarity. Conditional branched C4 example
without assuming a measured human rate or chain preference.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_acad8 import isobutyryl
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BranchedActivation(Component):
    source = (
        "Assume forward Mg-replete pulse. At 3 U ATP and unit "
        "acid and CoA choose one T per stage to match ACSM4 "
        "reference time. Hold acyl-AMP on enzyme until CoA arrives."
    )
    active: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activation = parameter(1 / (3 * U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(
        rate=activation * active * acid * atp,
        per_cycle=[move(1, active, intermediate), spend(1, acid), spend(1, atp), form(1, ppi)],
        publish_extent=True,
    )
    release = cycle(
        rate=transfer * intermediate * free,
        per_cycle=[move(1, intermediate, active), move(1, free, product), form(1, amp)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_acsm3", U)
acid = cell.stock(matrix, "isobutyrate", U)
held = cell.stock(matrix, "acsm3_isobutyryl_amp", U)
route = BranchedActivation(active=active, acid=acid, intermediate=held, free=coa,
                           product=isobutyryl, atp=atp_m, amp=amp, ppi=ppi)
# PMID 29449567 Data 2 row 6692. Human nondividing hepatocyte
# half-life mean of 336.703 and 346.113 h for free enzyme at
# 10 min/T locally. Assume protection while occupied.
loss = 0.693147 / (341.408 * 6 * T)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("acsm3_rest_access"),
    synthesis(active, loss * (1 * U), source="Balance unit imported enzyme."),
    degradation(active, loss, source="Hepatocyte turnover proxy above."),
)
# Compare ACAD8 supply with and without CoA at equal acid input.
# Diphosphate released minus AMP released equals bound adenylate.
start: dict[Stock, Quantity] = {active: 1 * U, acid: 0 * U, held: 0 * U}


# ACSM3 (UniProt Q53FZ2, RHEA:48340) supplies the matrix pool read by BranchedActivation.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and matrix location. Assume
# shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ACSM3", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
