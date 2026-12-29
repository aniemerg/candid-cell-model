"""CPX-658 and PMID 10831591. Human erythrocyte GYPC, p55
and protein 4.1R support three pairwise contacts. Select one route
through a 1:1 GYPC:MPP1 pair, permitting attachment to an existing
spectrin-actin-4.1R junction or recruitment of free 4.1R first.
Treat membrane contacts as compatible with spectrin binding.

At fixed EPB41 vary GYPC and compare adducin access. Count GYPC
and MPP1 once each in pair, ternary and fixed, EPB41 once in
ternary and fixed. Fixed also holds one ACTB equivalent and two
of each spectrin chain. Closed erythroid pulse without new synthesis.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_sptb import band41, bridge, junction
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JunctionAnchor(BAF45Binding):
    source = (
        "Use common 1/(U T) encounter and 0.5/T departure as for "
        "the free spectrin bridge, no cooperativity and fixed CaM."
    )


gypc, mpp1, pair, ternary, fixed = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "erythroid_gypc", "erythroid_mpp1", "gypc_mpp1", "gypc_mpp1_epb41",
        "gypc_mpp1_epb41_spectrin_actb",
    )
)
parts: tuple[Component, ...] = (
    *(Access(pool=s).named("gypc_access_" + str(i))
      for i, s in enumerate((pair, band41, bridge, ternary, fixed))),
    *(JunctionAnchor(scaffold=base, partner=client, assembled=product).named(label)
      for base, client, product, label in (
          (gypc, mpp1, pair, "gypc_p55_pair"),
          (pair, band41, ternary, "gypc_p55_epb41"),
          (ternary, junction, fixed, "gypc_spectrin_capture"),
          (pair, bridge, fixed, "gypc_bridge_capture"),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
