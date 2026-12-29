"""Relay insulin-responsive PI3K lipid to the eIF4B reserve.

OPM-P01308-P23588. Insulin is an extracellular signal. PMID 21436455
concerns a distinct FGF19 route. PMID 18836482 supports PKB-mediated
Ser422 phosphorylation in an insulin response and direct transfer in
vitro. Select AKT1 and borrow the l06_s6k2 limiting reserve assumption.
PMID 15718470 supports RICTOR-mTOR phosphorylation at AKT Ser473 and
facilitation of PDPK1 action at Thr308. Model this order only.

Provide insulin and IRS1 in l06_insr and l01_tns2 with available PI3K,
inactive AKT1, competent PDPK1 and eIF4B reserve. Keep other PIP3 inputs
fixed. Compare reserve release and l06_linear initiation with or without
the AKT transfer. Count AKT1 in both partial and fully marked forms,
including CLK2 intermediates. Two ATP per completion of AKT activation
and one more per newly available eIF4B. No phosphate consumed from PIP3.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l04_brf1_akt import active as akt
from runs.contributions.l04_clk2 import inactive
from runs.contributions.l06_linear import accessory
from runs.contributions.l06_s6k2 import reserve
from runs.contributions.l06_tek import pip3
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InitiationSignal(Component):
    source = (
        "Rapid membrane "
        "recruitment with negligible PIP3 depletion, half "
        "occupancy at 0.5 U. Match S6K2 rate at unit kinase and ATP, "
        "and allow two reserve pools/T for both kinases together."
    )
    pdpk: Stock = reads_amount(U)
    mtor: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    prime = parameter(1 / (U * U * T), nonnegative=True)
    activate = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(client, capacity=ceiling * client, grant=proportional)
    _recruited = signal / (0.5 * U + signal)
    ser473 = cycle(rate=prime * mtor * bare * _recruited * atp,
                   per_cycle=[move(1, bare, primed), move(1, atp, adp)], publish_extent=True)
    thr308 = cycle(rate=activate * pdpk * primed * _recruited * atp,
                   per_cycle=[move(1, primed, kinase), move(1, atp, adp)], publish_extent=True)
    ser422 = cycle(rate=transfer * kinase * client * atp,
                   per_cycle=[move(1, client, available), move(1, atp, adp)], publish_extent=True)


pdpk = cell.stock(cytosol, "active_pdpk1", U)
mtorc2 = cell.stock(cytosol, "active_mtorc2", U)
primed = cell.stock(cytosol, "akt1_s473", U)
# The unconditional 1 T folding of the MEIS3 precursor that used to sit
# in this component is replaced by the Ser241 activation-loop
# phosphorylation of l10b_pdpk1_s241 (R-HSA-9860796, PMID 16780920),
# which costs one ATP and is gated on PIP3 and the flow context. That
# module imports the active kinase declared here and nothing is
# imported back, so the one owner of that step now lives there.
route = InitiationSignal(pdpk=pdpk, mtor=mtorc2, signal=pip3,
                         bare=inactive, primed=primed, kinase=akt, client=reserve,
                         available=accessory, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route, degradation(pdpk, 0.1 / T, source="Borrow active AKT1 10 T lifetime."),
    synthesis(mtorc2, 0.1 * U / T, source="Assume steady assembly at 1 U."),
    degradation(mtorc2, 0.1 / T, source="Borrow active AKT1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {pdpk: 0 * U, mtorc2: 1 * U, primed: 0 * U}
