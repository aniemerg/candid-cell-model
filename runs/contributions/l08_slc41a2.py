"""Q96JW4 RHEA:29827. PMID 16984228 reports increased net
26Mg uptake in DT40 cells expressing SLC41A2 without an associated
new current. Model effective Mg entry only in an inward uptake pulse.
Counterions and driving force remain unresolved.

At fixed NIPA2 compare surface recruitment as SLC41A2 drains bath
Mg. Follow Mg export via SLC41A1 and consequent Na pump demand.
Count Mg across both pools including exchange with organelles.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l07_slc41a1 import mg_in, mg_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MagnesiumEntry(Component):
    source = (
        "Assume saturating turnover 0.1/T and 1 U bath midpoint, "
        "matching 0.05/T per carrier at SLC41A1 reference Mg. "
        "No inferred transport stoichiometry beyond Mg itself."
    )
    active: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    maximum = parameter(0.1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    entry = flow(source=outside, target=inside, rate=maximum * active * outside / (half + outside),
                 publish_total=True)


active = cell.stock(cytosol, "surface_slc41a2", U)
route = MagnesiumEntry(active=active, outside=mg_out, inside=mg_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional delivery of surface SLC41A2."),
    degradation(active, 0.1 / T, source="Assume mean residence 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
