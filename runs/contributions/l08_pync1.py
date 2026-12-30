"""Human-GEM MAR08301 with an explicit counter-substrate.

MAR20153. PMID 25320081 reports UTP uptake against internal dCTP
in liposomes. Extend to both directions as in the reconstruction.
At fixed dCTP compare matrix POLG substrate and TPK1 demand with
and without initial matrix UTP. Each net import returns one UTP
to the accessible cytosolic pool, separate from glycan reserves.

MAR20160 adds the same study's UTP versus TTP pair. Compare
POLG dCTP supply as dTTP takes a share of the finite matrix
UTP pulse. Net UTP return equals net dCTP entry plus net dTTP
and dTDP entry through the UTP pair, before cytosolic UTP consumption.

MAR20161. Adopt GEM dTDP versus UTP within the same substrate
classes. Assume buffered charge imbalance and fixed membrane
conditions. Compare NME6 dTTP recovery at fixed cytosolic dTDP
with varied matrix UTP. Bind the carrier in l08_pync1_pairs
after the NME6 branch has defined the matrix diphosphate.

Compare mitochondrial RNA extension at fixed SLC25A36 supply and
varied NME4 output. One dTTP entering removes one matrix CTP. Sum
dTTP across both sides, accounting for cytosolic kinase fluxes.
The two triphosphates carry equal assumed charge. Outer membrane
access equilibrates rapidly as in l03_nme4.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_polg2 import dctp as matrix_dc
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThymidineExchange(Component):
    source = (
        "PMID 25320081 human recombinant SLC25A33 reconstitution "
        "supports obligate pyrimidine di- and triphosphate exchange. "
        "Select dTTP against CTP. Assume equal effective volumes, "
        "1 U binding scales and 1/T maximum as in l08_pync2. "
        "Resolve only heterologous exchange."
    )
    carrier: Stock = reads_amount(U)
    tc: Stock = reads_amount(U)
    tm: Stock = reads_amount(U)
    cc: Stock = reads_amount(U)
    cm: Stock = reads_amount(U)
    dc: Stock = reads_amount(U)
    dm: Stock = reads_amount(U)
    uc: Stock = reads_amount(U)
    um: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    pm: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _rate = turnover * carrier / (half + tc + cc + dc + uc + pc) / (half + tm + cm + dm + um + pm)
    dp_in = cycle(rate=_rate * pc * um, per_cycle=[move(1, pc, pm), move(1, um, uc)], publish_extent=True)
    dp_out = cycle(rate=_rate * pm * uc, per_cycle=[move(1, pm, pc), move(1, uc, um)], publish_extent=True)
    dt_in = cycle(rate=_rate * tc * um, per_cycle=[move(1, tc, tm), move(1, um, uc)], publish_extent=True)
    dt_out = cycle(rate=_rate * tm * uc, per_cycle=[move(1, tm, tc), move(1, uc, um)], publish_extent=True)
    dc_in = cycle(rate=_rate * dc * um, per_cycle=[move(1, dc, dm), move(1, um, uc)], publish_extent=True)
    dc_out = cycle(rate=_rate * dm * uc, per_cycle=[move(1, dm, dc), move(1, uc, um)], publish_extent=True)
    enter = cycle(rate=_rate * tc * cm, per_cycle=[move(1, tc, tm), move(1, cm, cc)], publish_extent=True)
    leave = cycle(rate=_rate * tm * cc, per_cycle=[move(1, tm, tc), move(1, cc, cm)], publish_extent=True)


active = cell.stock(matrix, "inner_membrane_slc25a33", U)
local = cell.stock(matrix, "dttp", U)
matrix_utp = cell.stock(matrix, "utp", U)
parts: tuple[Component, ...] = (
    Access(pool=matrix_dc).named("matrix_dctp_access"),
    synthesis(active, 0.05 * U / T, source="Assume import and insertion sustain 1 U."),
    degradation(active, 0.05 / T, source="Assume 20 T residence of mature sites."),
)
start: dict[Stock, Quantity] = {active: 1 * U, local: 0 * U, matrix_utp: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=matrix_utp).named("bl_l08_pync1_matrix_utp_access"),
)
