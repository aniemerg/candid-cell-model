"""Tissue-specific ATG9B makes a second leaflet accessible to ER lipids.

Q674R7 RHEA:38571. PMID 37938170 supports homotrimeric human
ATG9B and scrambling in a reconstituted membrane. Extrapolate
fluorescent PE results to PC and PS without substrate preference.
PMID 30952800 motivates adding PC to the ATG2A tracer routes.
Compare PITPNA and ORP6 access at equal PI3P and ATG2A input.
Each tracer balance includes ER, exposed and lumen-facing amounts
as well as the existing downstream destinations.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_pitpna import er_pc
from runs.contributions import l09_atg2a as bridge
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ATG9BScrambling(Component):
    source = (
        "Assume equal effective leaflet sizes. Set symmetric passage "
        "at 1/(U T), fourfold the maximal unit bridge coefficient, "
        "for rapid intramembrane mixing. No ATP coupling or fixed "
        "exchange ratio. Independent dilute tracer approximation."
    )
    trimer: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    mixing = parameter(1 / (U * T), nonnegative=True)
    inward = flow(source=exposed, target=distal, rate=mixing * trimer * exposed, publish_total=True)
    outward = flow(source=distal, target=exposed, rate=mixing * trimer * distal, publish_total=True)


active = cell.stock(cytosol, "phagophore_atg9b_trimer", U)
pc = cell.stock(cytosol, "phagophore_exposed_pc", U)
distal_pc = cell.stock(cytosol, "phagophore_distal_pc", U)
distal_ps = cell.stock(cytosol, "phagophore_distal_ps", U)
transfer = bridge.PhagophoreTransfer(carrier=bridge.active, signal=bridge.pi3p,
                                    er=er_pc, patch=pc).named("atg2a_pc_transfer")
parts: tuple[Component, ...] = (
    transfer,
    ATG9BScrambling(trimer=active, exposed=pc, distal=distal_pc).named("atg9b_pc"),
    ATG9BScrambling(trimer=active, exposed=bridge.patch, distal=distal_ps).named("atg9b_ps"),
    Access(pool=pc).named("phagophore_pc_access"),
    Access(pool=bridge.patch).named("phagophore_ps_access"),
    synthesis(active, 0 * U / T, source="Optional assembled trimer pulse."),
    degradation(active, 0.1 / T, source="Borrow ATG2A 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, pc, distal_pc, distal_ps)}
