"""R03 Q9NZB8 GO:0061798 and GO:0061799 IMP 725234 and 725240.
PMID 31996372, human cell fractionation and localization: distinguish
matrix MOCS1A and processed MOCS1B. PMID 15180982 and UniProt Q1JQD7
cofactor annotation motivate a two-cluster form. Borrow two [4Fe-4S]
sites from the mammalian model, ignoring order and partial activity.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_niaufx import machinery, small
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MocsMaturation(Component):
    source = (
        "Borrow l01_niaufx late pairing kinetics for both successive sites. "
        "Two transferable [2Fe-2S] per step. Assume shared throughput "
        "of twice the pool per T including METTL17 demand. Retirement "
        "removes loaded iron and sulfur from tracked supply."
    )
    small_pool: Stock = reads_amount(U)
    loader: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(small_pool, capacity=ceiling * small_pool, grant=proportional)
    transfer = parameter(0.25 / (U * U * U * T), nonnegative=True)
    first = cycle(rate=transfer * loader * small_pool * small_pool * empty,
                  per_cycle=[spend(2, small_pool), move(1, empty, partial)])
    second = cycle(rate=transfer * loader * small_pool * small_pool * partial,
                   per_cycle=[spend(2, small_pool), move(1, partial, loaded)])


class PrecursorFormation(Component):
    source = (
        "Q9NZB8 RHEA-equivalent net stoichiometry from GO definitions. "
        "Assume buffered SAM and reducing capacity. One GTP skeleton per "
        "cPMP plus PPi. Choose 1 T per step at 1 U so loading can limit "
        "precursor availability. Downstream Mo insertion unresolved."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    cyclase = parameter(1 / (U * T), nonnegative=True)
    synthase = parameter(1 / (U * T), nonnegative=True)
    cyclize = flow(source=donor, target=intermediate, rate=cyclase * first * donor)
    finish = cycle(rate=synthase * second * intermediate,
                   per_cycle=[move(1, intermediate, precursor), form(1, diphosphate)])


apo = cell.stock(matrix, "apo_mocs1a", U)
partial = cell.stock(matrix, "single_cluster_mocs1a", U)
a = cell.stock(matrix, "active_mocs1a", U)
b = cell.stock(matrix, "active_mocs1b", U)
gtp = cell.stock(matrix, "gtp", U)
cyclic = cell.stock(matrix, "cyclo_dihydro_gtp", U)
cpmp = cell.stock(matrix, "cpmp", U)
ppi = cell.stock(matrix, "mocs1_ppi", U)
loading = MocsMaturation(small_pool=small, loader=machinery, empty=apo, partial=partial, loaded=a)
conversion = PrecursorFormation(first=a, second=b, donor=gtp, intermediate=cyclic,
                                precursor=cpmp, diphosphate=ppi)
parts: tuple[Component, ...] = (
    loading, conversion,
    synthesis(apo, 0 * U / T, source="Optional 1 U imported apo pulse with no replenishment."),
    degradation(a, 0.05 / T, source="Borrow 20 T late ISC active lifetime, stable intermediates."),
    synthesis(b, 0.05 * U / T, source="Balance processed supply at one unit."),
    degradation(b, 0.05 / T, source="Assume same lifetime as A."),
)
# Supply 8 U iron and cysteine for one full maturation in isolation.
start: dict[Stock, Quantity] = {
    apo: 0 * U, partial: 0 * U, a: 0 * U, b: 1 * U, gtp: 1 * U,
    cyclic: 0 * U, cpmp: 0 * U, ppi: 0 * U,
}
