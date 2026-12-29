"""O00217 RHEA:29091 applies only to assembled complex I.
PMC8577454 describes the N6a and N6b [4Fe-4S] centers of
NDUFS8 in the Q module. Count NDUFS7 with its separate N2
cluster in the complementary set.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_niaufx import LateCluster, machinery, small
from runs.contributions.l03_ndufs2 import module
from runs.contributions.l03_ndufv1 import ComplementarySet
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class RelayLoading(LateCluster):
    source = (
        "Borrow late matrix ISC pairing and implicit reducing power. "
        "Assume equivalent sites and one T per loading at 2 U small "
        "clusters and unit machinery. Leave N6a vs N6b order open."
    )


class QAssembly(ComplementarySet):
    source = (
        "Assume one fully loaded NDUFS8 per precursor containing "
        "NDUFS2, NDUFS3 and NDUFS7 with one T unit assembly time. "
        "Place this cohort before the optional NDUFAF7 step."
    )


apo, partial, holo, rest = (
    cell.stock(matrix, name, U) for name in (
        "apo_ndufs8", "single_cluster_ndufs8", "loaded_ndufs8", "q_module_without_ndufs8",
    )
)
class TerminalLoading(LateCluster):
    source = (
        "O75251, PMC8577454. One terminal N2 [4Fe-4S] center "
        "per NDUFS7. Same pooled two-cluster cost and 1 T "
        "reference wait as for either site of NDUFS8."
    )


class TerminalAssembly(ComplementarySet):
    source = (
        "Pool NDUFS2 and NDUFS3 as the initial pair. Require "
        "N2 occupancy before admitting one NDUFS7, assuming "
        "1 T assembly at unit partner. Ordering relative to "
        "NDUFS8 is illustrative. No autonomous quinone reduction."
    )


apo7 = cell.stock(matrix, "apo_ndufs7", U)
loaded7 = cell.stock(matrix, "n2_loaded_ndufs7", U)
pair = cell.stock(matrix, "ndufs2_ndufs3_pair", U)
parts: tuple[Component, ...] = (
    TerminalLoading(machinery=machinery, small=small, apo=apo7, holo=loaded7),
    TerminalAssembly(loaded=loaded7, partners=pair, complete=rest),
    RelayLoading(machinery=machinery, small=small, apo=apo, holo=partial).named("ndufs8_first"),
    RelayLoading(machinery=machinery, small=small, apo=partial, holo=holo).named("ndufs8_second"),
    QAssembly(loaded=holo, partners=rest, complete=module),
)
# Closed pulse. PMID 29449567 Data 2 row 2972 hepatocyte half-lives
# 129.087 and 125.844 h do not isolate intermediate turnover.
# Vary small clusters with apo and rest. Each completed relay costs
# four small clusters that otherwise could supply NDUFV2 or MOCS1.
# Replace rest by pair and apo7 to include N2 explicitly. Completing
# all three centers now requires six [2Fe-2S] inputs per module.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (apo, partial, holo, rest, apo7, loaded7, pair)
}
