"""PMID 32726168. MKS1–B9D2–B9D1 forms a transition-zone
barrier in human RPE1 cells. Model deficient GPR161 enrichment
as net lateral escape to periciliary membrane. Existing TULP3
transport can reload escaped receptor. Coated GPR161 still follows
only the ARL6 route. Assume already established cilia.

At fixed MKS1 and B9D1 vary local B9D2. Compare ciliary Gs exchange
and TULP3 demand. Count one GPR161 in each surface, loaded, ciliary,
coated and recycling equivalent. Both complexes hold one MKS1 and
B9D2. Only the localized trimer also retains B9D1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_fbf1 import MatrixRetention
from runs.contributions.l12_wdr19 import receptor, surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class B9Assembly(BAF45Binding):
    source = (
        "Assume sequential 1:1 contacts at 1/(U T) and 0.5/T "
        "as for TMEM216. Assume abundant zone positions and rapid "
        "localization only on completing the trimer."
    )


class ReceptorBarrier(MatrixRetention):
    source = (
        "Borrow FBF1 baseline 1/T lateral loss and 1 U half "
        "suppression. Resolve net outward drift against active "
        "re-entry. No direct contact with GPR161 assumed."
    )


mks, two, one, pair, barrier = states = tuple(cell.stock(cytosol, name, U) for name in (
    "basal_mks1", "basal_b9d2", "basal_b9d1", "mks1_b9d2", "tz_mks1_b9d2_b9d1",
))
parts: tuple[Component, ...] = (
    B9Assembly(scaffold=mks, partner=two, assembled=pair).named("mks1_b9d2_pair"),
    B9Assembly(scaffold=pair, partner=one, assembled=barrier).named("b9_zone_assembly"),
    Access(pool=pair).named("b9_intermediate_access"),
    ReceptorBarrier(matrix=barrier, free=receptor, outside=surface),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
