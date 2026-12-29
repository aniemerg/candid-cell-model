"""Compare NADPH access by TXNRD1 at fixed palmitoyl-DHAP input
and varying DHRS7B. Count one acyl chain and phosphoglycerol backbone
per substrate or product and conserve NADP(H). Resolve only the ester
substrate, keeping C16 lysophosphatidate distinct from ER oleoyl-LPA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcylGlyceroneReduction(Component):
    source = (
        "Q6IAN0 RHEA:17341 reductive direction, R-HSA-75883. PMID "
        "41948891 supports peroxisomal localization distinct from DHRS7. "
        "Assume substrate presented to cytosolic face and buffered H+. "
        "Use a dilute unit-stock turnover of 1/T like ER acylation. "
        "No mapping of hepatocyte half-lives (PMID 29449567) to T."
    )
    enzyme: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(
        rate=activity * enzyme * ketone * donor,
        per_cycle=[move(1, ketone, alcohol), move(1, donor, spent)], publish_extent=True,
    )


active = cell.stock(cytosol, "peroxisome_face_active_dhrs7b", U)
ketone = cell.stock(cytosol, "peroxisome_face_palmitoyl_dhap", U)
lpa = cell.stock(cytosol, "peroxisome_face_1_palmitoyl_lpa", U)
route = AcylGlyceroneReduction(enzyme=active, ketone=ketone, alcohol=lpa, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced membrane delivery at 1 U."),
    degradation(active, 0.05 / T, source="Borrow synthetic GPAT3 lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, ketone: 0 * U, lpa: 0 * U}
