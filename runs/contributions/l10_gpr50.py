"""Q13585. At equal ASMT supply and total MT1 compare extracellular
melatonin and Gi2 nucleotide exchange with and without GPR50.
Count one MT1 in each free, melatonin-bound or heterodimer state,
and GPR50 only in the free orphan and heterodimer pools.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_mt1 import receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MT1Partition(EffectorBinding):
    source = (
        "PMID 16778767 intact-cell heterodimerization suppresses "
        "high-affinity binding and Gi coupling on the associated MT1 "
        "protomer. Assume mutual exclusion at low ligand and 1:1 "
        "association of unoccupied receptors. Borrow 1/(U T) capture "
        "and 2 T dwell, closed surface pulses as in l05_mt1."
    )


orphan = cell.stock(cytosol, "surface_gpr50", U)
pair = cell.stock(cytosol, "gpr50_mtnr1a", U)
parts: tuple[Component, ...] = (
    MT1Partition(site=receptor, free=orphan, bound=pair),
    Access(pool=receptor).named("free_mtnr1a_access"),
)
start: dict[Stock, Quantity] = {orphan: 0 * U, pair: 0 * U}
