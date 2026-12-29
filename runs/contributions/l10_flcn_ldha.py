"""Q8NFG4. Conditional epithelial cohort. At matched pyruvate and
total mobile folliculin compare LDH-A turnover and ciliary LKB1
recruitment as kinesin access varies. Count four A chains and one
effective FLCN per occupied tetramer. Leave RagC GAP activity with
the separately assembled FLCN-FNIP cohort.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_flcn_kif3 import mobile
from runs.contributions.l03_ldha import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FolliculinOccupancy(EffectorBinding):
    source = (
        "PMID 34381247 direct FLCN interaction inhibits LDHA. "
        "Use limiting case of one inhibitory encounter suppressing "
        "the whole A4 tetramer in both directions. Assume mobile "
        "FLCN available before kinesin capture, binding 1/(U T) "
        "as for transport and 2 T dwell with protection from loss. "
        "Do not extend to mixed LDH isoforms."
    )


held = cell.stock(cytosol, "mobile_flcn_ldh_a4", U)
parts: tuple[Component, ...] = (
    FolliculinOccupancy(site=active, free=mobile, bound=held),
    Access(pool=active).named("ldha_tetramer_access"),
    Access(pool=mobile).named("mobile_flcn_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
