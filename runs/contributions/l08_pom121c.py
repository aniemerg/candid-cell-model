"""Optional human paralog supply during envelope recovery.

A8CG34, PMID 17900573. Two full-length POM121 products detected in
HeLa cells, with reduced NPC assembly after combined depletion. Assume
POM121C contributes one competent membrane equivalent to the shared
POM121 pool. Equal competence and mixed-paralog assemblies are hypotheses.
Exclude soluble variants. Do not infer direct NLS recognition from IBA.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l08_pom121 import membrane
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Pom121cDelivery(Component):
    source = (
        "Assume permissive cotranslational membrane insertion and a "
        "1 T effective delay for ER-associated chains to reach available "
        "envelope sites, comparable to the illustrative anchoring time. "
        "Stable transcript and membrane protein during this pulse."
    )
    inserted: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    delivery = parameter(1 / T, nonnegative=True)
    arrive = flow(source=inserted, target=ready, rate=delivery * inserted, publish_total=True)


message = cell.stock(cytosol, "pom121c_full_length_mrna", U)
engaged = cell.stock(cytosol, "pom121c_ribosomes", U)
inserted = cell.stock(cytosol, "er_inserted_pom121c", U)
translation = tr.Translation(message=message, free=tr.free, engaged=engaged,
                             product=inserted).named("translate_pom121c")
route = Pom121cDelivery(inserted=inserted, ready=membrane)
parts: tuple[Component, ...] = (translation, route)
# Compare anchoring at equal limiting background POM121 with varying
# message. Count completions as inserted plus cumulative delivery.
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U, inserted: 0 * U}
