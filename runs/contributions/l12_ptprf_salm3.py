"""PMID 26321637. Select a neuronal surface pulse in which PTPRF
bears mini-exon B. Resolve the presynaptic side with PPFIA3-bound
receptors. External SALM3 pairs belong to the neighboring cell,
separate from the postsynaptic SALM3 pool used by l01_salm3.

Test whether contact residence restricts LAR return to TRIO at equal
liprin supply. Count one apposed dimer, two LAR and two liprins per
occupied bridge. Only unbridged clusters dissociate in this limit.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ppfia3 import cluster
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LarAdhesion(BAF45Binding):
    source = (
        "Extrapolate 2:2 SALM3:PTP sigma geometry from PMC7360590 to "
        "LAR. Assume liprin-bound tails remain compatible with external "
        "adhesion, no additional catalytic change. Borrow l01_salm3 "
        "4 T contact duration and assume 1/(U T) pair capture."
    )


external = cell.stock(cytosol, "apposed_salm3_dimer", U)
bridge = cell.stock(cytosol, "ppfia3_ptprf_salm3_trans_pair", U)
parts: tuple[Component, ...] = (
    Access(pool=cluster).named("ppfia3_lar_cluster_access"),
    LarAdhesion(scaffold=cluster, partner=external, assembled=bridge, release=0.25 / T),
)
start: dict[Stock, Quantity] = {external: 0 * U, bridge: 0 * U}
