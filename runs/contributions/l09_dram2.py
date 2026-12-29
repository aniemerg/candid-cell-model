"""Retinal scenario for enzyme delivery, downstream of carrier fusion.

R03 Q6UX65 rows 495406–7 (IMP, IDA). Human iPSC-derived retinal cells,
PMC11368688, show altered lysosomal enzyme abundance and activity and
suggest trafficking defects. Use PPT1 availability as a replaceable
connection. Direct recruitment of fusion slots by DRAM2 is unresolved.
The precursor stock indexes cargo at the receiving lysosomal boundary,
not already active luminal PPT1.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_ppt1 import ppt1, precursor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EnzymeDelivery(Component):
    source = (
        "PMC11368688. Treat membrane DRAM2 abundance as a proxy for "
        "trafficking competence. Assume basal delivery persists, with "
        "equal DRAM2-dependent and basal rates at 1 U. Competing missorting "
        "is a hypothesis. Track diverted enzyme equivalents separately."
    )
    regulator: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    diverted: Stock = reads_amount(U)
    basal = parameter(0.5 / T, nonnegative=True)
    facilitated = parameter(0.5 / (U * T), nonnegative=True)
    diversion = parameter(0.25 / T, nonnegative=True)
    deliver = flow(source=waiting, target=active,
                   rate=(basal + facilitated * regulator) * waiting, publish_total=True)
    missort = flow(source=waiting, target=diverted, rate=diversion * waiting)


dram2 = cell.stock(lysosome, "membrane_dram2", U)
diverted = cell.stock(lysosome, "missorted_ppt1", U)
traffic = EnzymeDelivery(regulator=dram2, waiting=precursor, active=ppt1, diverted=diverted)
parts: tuple[Component, ...] = (
    traffic, Access(pool=precursor).named("ppt1_delivery_access"),
    synthesis(dram2, 0.1 * U / T, source="Synthetic retinal context maintaining 1 U."),
    degradation(dram2, 0.1 / T, source="Assume mean 10 T membrane lifetime."),
)
# Compare acylated cargo remaining at fixed input under different
# facilitated rates. PPT1 supply and loss remain owned by l09_ppt1.
start: dict[Stock, Quantity] = {dram2: 1 * U, diverted: 0 * U}
