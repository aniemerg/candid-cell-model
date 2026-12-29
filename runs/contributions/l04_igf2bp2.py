"""An optional IGF2 leader-3 message cohort accesses shared ribosomes.

Reactome R-HSA-428293 and human cell and reporter data PMC3110954
support phosphorylated IMP2 binding and internal entry on the L3
isoform. Supply competent phosphoprotein explicitly. Neither the
L4 isoform nor upstream kinase identity is inferred from existing
mTOR complexes. Count only the IMP2-dependent translation increment.
Protein is prepro-IGF2 equivalents before secretion and maturation.

At fixed L3 input compare 0.1 and 1 U competent IGF2BP2. Follow
occupied templates and free ribosomes available to ACTB. Count one
factor per occupied message, both closed cohorts over this short
window. Engagement does not consume templates. Committed ribosomes
finish after dissociation. Include engaged in the shared total.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LeaderThreeBinding(Component):
    source = (
        "PMC3110954. Assume 1/T encounter at unit active factor and "
        "1 T residence, comparable to shared ribosome loading. Borrow "
        "completion kinetics only, leaving other initiation factors implicit."
    )
    factor: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * factor * message,
                 per_cycle=[spend(1, factor), spend(1, message), form(1, occupied)])
    release_message = cycle(rate=release * occupied,
                            per_cycle=[spend(1, occupied), form(1, factor), form(1, message)])


active = cell.stock(cytosol, "competent_phospho_igf2bp2", U)
message = cell.stock(cytosol, "igf2_leader3_mrna", U)
bound = cell.stock(cytosol, "igf2bp2_igf2_leader3", U)
engaged = cell.stock(cytosol, "igf2_leader3_ribosomes", U)
product = cell.stock(cytosol, "igf2_precursor", U)
binding = LeaderThreeBinding(factor=active, message=message, occupied=bound)
production = tr.Translation(message=bound, free=tr.free, engaged=engaged,
                            product=product).named("igf2_l3_translation")
parts: tuple[Component, ...] = (binding, production)
start: dict[Stock, Quantity] = {active: 0 * U, message: 0 * U, bound: 0 * U, engaged: 0 * U, product: 0 * U}
