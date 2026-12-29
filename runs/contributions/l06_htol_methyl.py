"""Human-GEM 2.2.0 MAR04563 (CC BY 4.0) reaction only.
5-hydroxytryptophol lacks the catechol motif. Use a conditional
pineal hydroxyindole methyltransferase branch, leaving COMT
and TOMT unchanged. Compare oxidation back to aldehyde and SAM
remaining for melatonin with matched serotonin and varying NADH.
Count one methyl donor converted to SAH per methoxy alcohol.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_asmt import asmt, sam, sah
from runs.contributions.l05_htol import alcohol
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HydroxyindoleTransfer(Component):
    source = (
        "PMID 8229644 rabbit and hen pineal activity. Extrapolate "
        "conditionally to human ASMT P46597 at a tenth of the "
        "l05_asmt N-acetylserotonin coefficient as a weak side "
        "reaction in dilute mixed substrate. No human rate inferred. "
        "Assume rapid SAM and SAH exchange, protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * substrate * donor,
                     per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


product = cell.stock(cytosol, "5_methoxytryptophol", U)
parts: tuple[Component, ...] = (
    HydroxyindoleTransfer(enzyme=asmt, substrate=alcohol, product=product, donor=sam, spent=sah),
    Access(pool=alcohol).named("cytosolic_5_htol_access"),
)
start: dict[Stock, Quantity] = {product: 0 * U}
