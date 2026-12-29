"""MAR05317. Proximal tubule cohort with distal Na pathways off.

Compare interstitial tryptophan and WARS1 substrate after an equal
filtrate pulse with and without TAT1. Follow one Na from the renal
lumen to cytosol per uptake and count tryptophan across filtrate,
cytosol, charged forms and the distinct basolateral bath.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_smct2 import na as lumen
from runs.contributions.l06_wars1 import trp
from runs.contributions.l10_nak import sodium_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RenalRecovery(Component):
    source = (
        "PMC9515494 polarized tryptophan handling. Count only mature "
        "B0AT1 with collectrin as the renal partner, assembly implicit. "
        "Use Human-GEM 1:1 Na coupling. Assume low-affinity 1 mM midpoint "
        "at LAT2 0.1 mM/U, 1 U Na midpoint, inward voltage and 1/T "
        "turnover as for l08_sit1_pro. Omit other luminal neutral cargo."
    )
    carrier: Stock = reads_amount(U)
    filtrate: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    half = parameter(10 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    uptake = cycle(
        rate=turnover * carrier * filtrate / (half + filtrate) * no / (1 * U + no),
        per_cycle=[move(1, filtrate, inside), move(1, no, ni)], publish_extent=True,
    )


active = cell.stock(cytosol, "apical_slc6a19_collectrin", U)
filtrate = cell.stock(cytosol, "renal_luminal_tryptophan", U)
parts: tuple[Component, ...] = (
    RenalRecovery(carrier=active, filtrate=filtrate, inside=trp, no=lumen, ni=sodium_in),
    synthesis(active, 0 * U / T, source="Optional assembled proximal tubule cohort."),
    degradation(active, 0.1 / T, source="Borrow SLC6A15 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, filtrate: 0 * U}
