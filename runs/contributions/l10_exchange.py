"""Finite illustrative ATP supply. Reuse atp_c/adp_c and atp_m/adp_m in other demands.

Only adenine nucleotides are balanced here. Water, phosphate, proton transport,
membrane potential and ATP synthesis are outside this comparison. All initial
amounts, capacities and rate constants are synthetic.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.nucleotide_pools import atp_c


class AdenineExchange(Component):
    source = (
        "R03 P05141 SLC25A5 GO:0005471 (ISS rows 126402-3), GO:0005743. "
        "Assume net matrix ATP export only over this interval, with rapid "
        "outer membrane transit. One counter-transported ADP per ATP. "
        "The amount product is a proxy for encounter frequency."
    )
    matrix_atp: Stock = reads_amount(U)
    matrix_adp: Stock = reads_amount(U)
    cyt_atp: Stock = reads_amount(U)
    cyt_adp: Stock = reads_amount(U)
    export_rate = parameter(0.2 / (U * T), nonnegative=True)
    swap = cycle(
        rate=export_rate * matrix_atp * cyt_adp,
        per_cycle=[
            spend(1, matrix_atp), spend(1, cyt_adp),
            form(1, cyt_atp), form(1, matrix_adp),
        ],
        publish_extent=True,
    )


class CytosolicATPAccess(Component):
    source = "Assume proportional access to a limited turnover of available ATP."
    available: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    sharing = share(available, capacity=capacity * available, grant=proportional)


class PumpDemand(Component):
    source = (
        "R03 P38606 GO:0000221 (IDA 256846, V1 membership), GO:0046961 "
        "(IEA 256783,256785). Assume assembled V-ATPase with persistent "
        "load. Count cytosolic ATP hydrolyzed, without inferring pH."
    )
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(0.6 / T, nonnegative=True)
    hydrolyze = flow(source=atp, target=adp, rate=turnover * atp, publish_total=True)


adp_c = cell.stock(cytosol, "adp", U)
atp_m = cell.stock(matrix, "atp", U)
adp_m = cell.stock(matrix, "adp", U)
exchange = AdenineExchange(matrix_atp=atp_m, matrix_adp=adp_m, cyt_atp=atp_c, cyt_adp=adp_c)
access = CytosolicATPAccess(available=atp_c)
pump = PumpDemand(atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (exchange, access, pump)
start: dict[Stock, Quantity] = {
    atp_c: 1 * U, adp_c: 2 * U, atp_m: 3 * U, adp_m: 1 * U,
}
