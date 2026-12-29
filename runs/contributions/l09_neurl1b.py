"""Sequential Delta sorting with shared dynamin and donor supply.

A8MQ27. PMID 17003037 supports murine Neur2-mediated Delta
ubiquitination and targeting of internalized ligand to Hrs-positive
vesicles after Mib1-dependent entry. Transfer to human DLL1 and
assume prior MIB2 tagging also permits the same post-entry route.
The second ubiquitin package marks commitment without specifying
a chain linkage. No receptor engagement or degradation inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l09_mib2 as delta
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HrsArrival(Component):
    source = (
        "Assume permissive Hrs-positive compartment and effective "
        "1 T targeting after the second transfer, matching DLL1 "
        "uptake at unit dynamin."
    )
    sorted: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    target = flow(source=sorted, target=arrived, rate=transit * sorted, publish_total=True)


mib1 = cell.stock(cytosol, "surface_accessible_mib1", U)
active = cell.stock(cytosol, "endosome_accessible_neurl1b", U)
marked = cell.stock(cytosol, "neurl1b_marked_dll1", U)
arrived = cell.stock(cytosol, "hrs_positive_dll1", U)
# Match MIB2 unit transfer scales. Compare donor remaining for
# MIB2 at fixed DLL1 supply. Marked and arrived hold one ligand
# and two donor packages, including the original surface tag.
first = delta.Tagging(ligase=mib1, donor=delta.donor, client=delta.surface,
                      tagged=delta.tagged).named("mib1_dll1")
second = delta.Tagging(ligase=active, donor=delta.donor, client=delta.internal,
                       tagged=marked).named("neurl1b_dll1")
parts: tuple[Component, ...] = (
    first, second, HrsArrival(sorted=marked, arrived=arrived),
    Access(pool=delta.surface).named("surface_dll1_access"),
    *(synthesis(s, 0 * U / T, source="Optional sender-side pulse.") for s in (mib1, active)),
    *(degradation(s, 0.1 / T, source="Borrow MIB2 10 T lifetime.") for s in (mib1, active)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mib1, active, marked, arrived)}
