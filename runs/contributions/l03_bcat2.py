"""O15382 RHEA:18321 PMID 8702755. Select leucine and valine
from the mitochondrial branched-chain substrates. Preserve the
amino group on PMP between half reactions. Choose initial forward
interval with ketoacid removal and low glutamate. Keep matrix
ketoisocaproate separate from cytosolic BCAT1 output.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_bckdha import kiv
from runs.contributions.l03_lars2 import amino as leucine
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BranchedTransfer(Component):
    source = (
        "Assume equal capture coefficients for both donors and "
        "two one T waits at unit inputs per full transfer, matching "
        "illustrative BCAT1 scale. Count sites on loaded dimers. "
        "Only resting sites leave the short pulse."
    )
    resting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    leu: Stock = reads_amount(U)
    val: Stock = reads_amount(U)
    kic: Stock = reads_amount(U)
    kiv: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    leucine = cycle(
        rate=activity * resting * leu,
        per_cycle=[move(1, leu, kic), move(1, resting, loaded)], publish_extent=True,
    )
    valine = cycle(
        rate=activity * resting * val,
        per_cycle=[move(1, val, kiv), move(1, resting, loaded)], publish_extent=True,
    )
    release = cycle(
        rate=activity * loaded * keto,
        per_cycle=[move(1, loaded, resting), move(1, keto, glu)], publish_extent=True,
    )


plp, pmp, valine, kic = (
    cell.stock(matrix, name, U) for name in (
        "bcat2_plp", "bcat2_pmp", "valine", "alpha_ketoisocaproate",
    )
)
route = BranchedTransfer(resting=plp, loaded=pmp, leu=leucine, val=valine, kic=kic,
                         kiv=kiv, keto=alpha_ketoglutarate, glu=glutamate)
parts: tuple[Component, ...] = (
    route, Access(pool=plp).named("bcat2_access"),
    synthesis(plp, 0.05 * U / T, source="Balance unit imported PLP-bound sites."),
    degradation(plp, 0.05 / T, source="Assume 20 T resting lifetime as for ABAT."),
)
# Vary leucine at fixed valine and compare KIV delivery to BCKDH.
# Total amino donors used equals new glutamate plus residual PMP.
start: dict[Stock, Quantity] = {
    plp: 1 * U, pmp: 0 * U, valine: 0 * U, kic: 0 * U,
}
