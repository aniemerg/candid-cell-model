"""Reactome R-HSA-5624951, TNPO1 binding a KIF17 homodimer.
PMID 20526328 reports importin-beta2 binding inhibited by RanGTP
and a Ran gradient requirement for entry in cultured ciliated cells.

Optional ciliated neuronal state only. Treat the available dendritic
motor stock as mobile dimers before commitment to a trip. Their common
access to both destinations is an assumption. TNPO1 occupation removes
one free motor from the APBA1 delivery rate, without consuming vesicles.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_apba1 import motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CiliaryMotorCapture(Component):
    source = (
        "Assume one effective TNPO1 per dimer and a permissive Ran gradient. "
        "Borrow APBA1 capture and dissociation rates. Entry lumps transit, "
        "Ran-mediated release and receptor return over 1 T. Keep arrived "
        "motors in the cilium for this pulse. No independent Ran cycle."
    )
    receptor: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.25 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * receptor * dimer,
                 per_cycle=[move(1, dimer, complexed), spend(1, receptor)], publish_extent=True)
    release = cycle(rate=dissociation * complexed,
                    per_cycle=[move(1, complexed, dimer), form(1, receptor)])
    enter = cycle(rate=transit * complexed,
                  per_cycle=[move(1, complexed, arrived), form(1, receptor)], publish_extent=True)


tnpo1 = cell.stock(cytosol, "cilia_accessible_tnpo1", U)
bound = cell.stock(cytosol, "tnpo1_kif17_dimer", U)
ciliary = cell.stock(cytosol, "ciliary_kif17_dimer", U)
route = CiliaryMotorCapture(receptor=tnpo1, dimer=motor, complexed=bound, arrived=ciliary)
supply = synthesis(tnpo1, 0 * U / T, source="Give accessible TNPO1 only with a ciliary pulse.")
loss = degradation(tnpo1, 0.02 / T, source="Assume free receptor lifetime of 50 T like free KIF17.")
parts: tuple[Component, ...] = (route, supply, loss)
# Motor balance includes bound and arrived, plus free motor loss in l08_apba1.
start: dict[Stock, Quantity] = {tnpo1: 0 * U, bound: 0 * U, ciliary: 0 * U}
