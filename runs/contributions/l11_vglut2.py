"""Alternative glutamatergic vesicle cohort with VGLUT1 absent.

Vary the lumen acid pulse or V-ATPase recovery from displaced protons.
Compare GAD1 use of cytosolic glutamate and the shared vesicle load.
One glutamate arrives per cytosolic loss. In the uniport limit no
proton is debited for transport and voltage is externally maintained.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_vglut1 import vesicle, acid, glutamate, loaded
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AcidActivatedLoading(Component):
    source = (
        "Q9P2U8 RHEA:66336 PMID 11698620 BON membrane uptake and "
        "distinct vesicle populations. PMID 32439795 rat VGLUT2 "
        "structure motivates lumen H+ activation with permissive "
        "chloride. Select driven uniport in a short forward window. "
        "Assume independent unit midpoints in exchangeable amounts "
        "and 4/T maximum to match VGLUT1 at unit inputs."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    saturation = parameter(1 * U, within=(0.001, 1000))
    activation = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(4 / T, nonnegative=True)
    fill = flow(source=outside, target=inside,
                rate=turnover * carrier * outside / (saturation + outside) * lumen / (activation + lumen),
                publish_total=True)


carrier = cell.stock(vesicle, "active_vglut2", U)
parts: tuple[Component, ...] = (
    AcidActivatedLoading(carrier=carrier, outside=glutamate, inside=loaded, lumen=acid),
    synthesis(carrier, 0 * U / T, source="Optional VGLUT2-positive cohort."),
    degradation(carrier, 0.1 / T, source="Borrow VGLUT1 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
