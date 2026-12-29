"""P28331, PMIDs 30879903 and 31557978, complex I stability.
PMC8577454 and UniProt cofactor annotations motivate one [2Fe-2S]
and two [4Fe-4S] centers. Require full occupancy in the extra
N-module cohort. Leave RHEA:29091 to assembled l10_complex_i.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_niaufx import LateCluster, machinery, small
from runs.contributions.l03_ndufv1 import ComplementarySet
from runs.contributions.l03_ndufv2 import N1aInsertion, rest
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class N1bLoading(N1aInsertion):
    source = (
        "Assume direct delivery of one transferable small cluster "
        "to NDUFS1 at NDUFV2 unit rate before either larger center."
    )


class LargeCenter(LateCluster):
    source = (
        "Treat both [4Fe-4S] sites equivalently, using paired "
        "small clusters and existing matrix ISC machinery with "
        "unit T wait at 2 U small and 1 U machinery. Assume "
        "buffered reducing power and no cofactor loss."
    )


class S1Allocation(ComplementarySet):
    source = (
        "One loaded NDUFS1 per remaining partner set, before "
        "NDUFV2 and NDUFV1 by accounting convention. Borrow "
        "the same unit association time as those subunits."
    )


apo, first, second, loaded, other = (
    cell.stock(matrix, name, U) for name in (
        "apo_ndufs1", "n1b_ndufs1", "two_centers_ndufs1", "loaded_ndufs1",
        "complex_i_complement_before_s1_v1_v2",
    )
)
parts: tuple[Component, ...] = (
    N1bLoading(apo=apo, cluster=small, holo=first),
    LargeCenter(machinery=machinery, small=small, apo=first, holo=second).named("s1_second"),
    LargeCenter(machinery=machinery, small=small, apo=second, holo=loaded).named("s1_third"),
    S1Allocation(loaded=loaded, partners=other, complete=rest),
    # New sets here and N-module replacement in l03_n_module_salvage.
    Access(pool=loaded).named("loaded_ndufs1_access"),
)
# Closed pulse as for NDUFV2. PMID 29449567 Data 2 row 2965
# human hepatocyte half-lives 90.105 and 87.219 h pool all forms.
# Compare NDUFV2 loading across apo S1 inputs. Each completed S1
# retains five small-cluster equivalents, including after docking.
start: dict[Stock, Quantity] = {x: 0 * U for x in (apo, first, second, loaded, other)}
