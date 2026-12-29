"""R-HSA-8956040. PMID 22959436 supports reciprocal SCF and
COP9 occupancy. Select l09_cul1_assisted modified complex before
partner release or nuclear transfer. Compare FBXL14 delivery and
free NEDD8 against COP9 use on CUL5. Both new states retain CUL1,
RBX1, SKP1, FBXL14, CCC and DCUN1D2. Only occupied also contains
COP9 and NEDD8. COPS4 copies (PMID 35579278 row 8598) cannot
establish assembled, catalytically competent signalosome supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_cops5 import CullinRecovery, csn, mature
from runs.contributions.l09_cul1_assisted import modified, tethered, factor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScfRecovery(CullinRecovery):
    source = (
        "Follow event cofactor retention subject to an accessible "
        "CUL1 modification site. Borrow CUL5 encounter 1/(U T) "
        "and hydrolysis 1/T, buffering water. Return COP9 intact."
    )


class CofactorRelease(Component):
    source = (
        "Assume 2 T residence after NEDD8 removal matching the "
        "modified state. Retain CCC for reloading or CAND1 exchange."
    )
    held: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    off = parameter(0.5 / T, nonnegative=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, scaffold), form(1, cofactor)])


occupied = cell.stock(cytosol, "cop9_ccc_nedd8_scf_fbxl14_dcun1d2", U)
recovered = cell.stock(cytosol, "ccc_scf_fbxl14_dcun1d2", U)
parts: tuple[Component, ...] = (
    ScfRecovery(enzyme=csn, substrate=modified, bound=occupied, recovered=recovered, modifier=mature),
    CofactorRelease(held=recovered, scaffold=tethered, cofactor=factor),
    Access(pool=modified).named("ccc_modified_scf_access"),
)
start: dict[Stock, Quantity] = {occupied: 0 * U, recovered: 0 * U}
