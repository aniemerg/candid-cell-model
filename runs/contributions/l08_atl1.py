"""A finite ER contact pulse draws from the same GTP as eIF2 reloading.

Q8WXF7 rows 578538 and 578578 (PMID 38509071). Human ATL1 structures
(PMID 21368113) support trans dimers. Reconstituted vesicles (PMID
25825753) motivate transient, potentially unsuccessful tethering. Count
one active pair equivalent and two GTP per attempt, an assumed minimal
cost. No explicit oligomer assembly, water, proton or membrane geometry.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AtlastinFusion(Component):
    source = (
        "Q8WXF7. Assume independent GTP occupancy with half loading at "
        "1 U donor per site. At high donor and 1 U active pairs, allow "
        "one productive and one failed attempt per contact per T. Failure "
        "returns to the same state for another attempt. Both costs are "
        "synthetic, with GDP and phosphate released immediately."
    )
    pairs: Stock = reads_amount(U)
    open_contacts: Stock = reads_amount(U)
    fused: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    productive = parameter(1 / (U * T), nonnegative=True)
    futile = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U)
    _occupancy = donor / (half + donor)
    _ready = pairs * open_contacts * _occupancy * _occupancy
    fuse = cycle(
        rate=productive * _ready,
        per_cycle=[move(1, open_contacts, fused), move(2, donor, spent), form(2, phosphate)],
        publish_extent=True,
    )
    abort = cycle(
        rate=futile * _ready, per_cycle=[move(2, donor, spent), form(2, phosphate)],
        publish_extent=True,
    )


pairs = cell.stock(cytosol, "er_active_atl1_pair_equivalents", U)
contacts = cell.stock(cytosol, "er_apposed_contacts", U)
fused = cell.stock(cytosol, "er_fused_contacts", U)
fusion = AtlastinFusion(pairs=pairs, open_contacts=contacts, fused=fused,
                        donor=gtp, spent=gdp, phosphate=phosphate_c)
supply = synthesis(pairs, 0.05 * U / T, source="Net insertion of two-ATL1 capacity sets.")
loss = degradation(pairs, 0.1 / T, source="Assume 10 T lifetime and 0.5 U steady capacity.")
parts: tuple[Component, ...] = (
    supply, loss, fusion,
    # Policies declared with their stocks, in this owner's file. The loss above
    # and the HVR phosphorylation in l11b_atl1_hvr both draw on the pair
    # equivalents; this fusion and the one for the phosphorylated state both
    # draw on the apposed contacts, which l11b_atl1_hvr's tethering now forms.
    Access(pool=pairs).named("er_atl1_pair_access"),
    Access(pool=contacts).named("er_apposed_contact_access"),
)
# Compare a defined 0.5 U contact pulse with no contacts. Two times the
# sum of both extents is the incremental GTP use competing with reload.
start: dict[Stock, Quantity] = {pairs: 0.5 * U, contacts: 0.5 * U, fused: 0 * U}
