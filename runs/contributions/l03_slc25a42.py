"""Q86VD7 RHEA:72839, PMID 19429682 reconstituted human carrier
counter-exchange. PMID 40925986 supports mitochondrial CoA import.
Choose matrix ADP as counter-substrate, distinct from 3',5'-PAP.
Use the net CoA uptake limb for an externally supplied pulse. No
uniport, electrical cost estimate or other counter-substrate assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa as external_coa
from runs.contributions.l03_pdk4 import coa as matrix_coa
from runs.contributions.l03_timm9 import TIMCarrierDelivery, slots, timm22
from runs.contributions.l10_exchange import adp_c, adp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoAEntry(Component):
    source = (
        "Adopt 100 micromolar/U for free ADP and CoA as a local "
        "sensitivity convention. Use UniProt 55 and 71 micromolar "
        "affinities as half-response proxies, not oriented binding "
        "constants. Assume rapid outer membrane exchange and maximum "
        "one transfer/T per competent site, like unit TIMM22 passage."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    k_coa = parameter(0.71 * U, nonnegative=True)
    k_adp = parameter(0.55 * U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    exchange = cycle(
        rate=turnover * carrier * outside / (k_coa + outside) * counter / (k_adp + counter),
        per_cycle=[spend(1, outside), spend(1, counter), form(1, inside), form(1, released)],
        publish_extent=True,
    )


precursor, held, engaged, active = (
    cell.stock(matrix, name, U) for name in (
        "ims_slc25a42_precursor", "tim_bound_slc25a42", "timm22_slc25a42", "inserted_slc25a42",
    )
)
# Borrow the SLC25A20 small Tim and insertion route by carrier family.
delivery = TIMCarrierDelivery(free=slots, client=precursor, held=held, gate=timm22,
                              engaged=engaged, inserted=active).named("slc25a42_import")
transport = CoAEntry(carrier=active, outside=external_coa, inside=matrix_coa,
                     counter=adp_m, released=adp_c)
parts: tuple[Component, ...] = (
    delivery, transport,
    synthesis(precursor, 0 * U / T, source="Optional TOM-presented cohort."),
    degradation(active, 0.05 / T, source="Borrow SLC25A26 lifetime 20 T."),
)
# At fixed COASY supply vary precursor and compare PDC substrate
# availability. Each CoA gained in matrix removes one ADP from that face.
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, held, engaged, active)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l03_slc25a42_active_access"),
)
