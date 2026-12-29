"""P62847, PMID 34516797 human processome. Resolve a second
site-2-first cohort with both eS28 and eS24 outstanding, rather
than introducing 30S independently. Replace part of l05_rps24
diversion with this coefficient at matched total MRP activity.
Assume other MRP cofactors and earlier processing as there. One
large-subunit equivalent is released before either loading step.
Compare eS24 incorporation as the eS28 template pulse varies.

P62857. Human cell data PMID 29186115 link LeuCAG 3' RNA binding
to RPS28 translation and pre-18S processing. Represent the fragment
as a conditional closed pool. Assume 1/T encounter at unit input,
2 T residence, and twice basal initiation while bound. Both starts
use the same free ribosomes and completion step. No change to
template abundance. Borrow RPL31 import and RPS24 insertion.
Reallocate selected 30S from l05_rps24.pending here. The ordering
of eS28 before eS24 is assumed, each retained through maturation."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.protein_turnover import degradation
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions import translation as tr
from runs.contributions.l05_rps24 import pending, mrp, pre_rrna, remainder


class DualRequirement(Component):
    source = "Use up to the illustrative 1/(U T) RPS24 branch rate by reallocation."
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    diversion = parameter(0 / (U * T), nonnegative=True)
    split = cycle(rate=diversion * enzyme * precursor,
                  per_cycle=[spend(1, precursor), form(1, small), form(1, large)],
                  publish_extent=True)


class Es28Translation(Component):
    source = __doc__
    protein: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=protein, target=imported, rate=transit * protein)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    enhanced = parameter(2 / (U * T), nonnegative=True)
    incorporation = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * fragment * message,
                 per_cycle=[spend(1, fragment), spend(1, message), form(1, paired)])
    unbind = cycle(rate=release * paired,
                   per_cycle=[spend(1, paired), form(1, fragment), form(1, message)])
    recruit = cycle(rate=enhanced * paired * free,
                    per_cycle=[spend(1, free), form(1, engaged)], publish_extent=True)
    insert = cycle(rate=incorporation * imported * substrate,
                   per_cycle=[spend(1, imported), spend(1, substrate), form(1, pending)],
                   publish_extent=True)


protein = cell.stock(cytosol, "free_rps28", U)
imported = cell.stock(nucleus, "free_rps28", U)
message = cell.stock(cytosol, "rps28_mrna", U)
engaged = cell.stock(cytosol, "rps28_ribosomes", U)
fragment = cell.stock(cytosol, "leucag_3p_tsrna", U)
paired = cell.stock(cytosol, "rps28_mrna_leucag_fragment", U)
substrate = cell.stock(nucleus, "30s_waiting_rps28_rps24", U)
reaction = Es28Translation(
    protein=protein,
    imported=imported,
    message=message,
    engaged=engaged,
    fragment=fragment,
    paired=paired,
    substrate=substrate,
    pending=pending,
    free=tr.free,
)
parts: tuple[Component, ...] = (reaction,
    DualRequirement(enzyme=mrp, precursor=pre_rrna, small=substrate, large=remainder),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rps28"),
    degradation(protein, 0.1 / T, source="Borrow RPL31 loss for free cytosolic protein."),
)
start: dict[Stock, Quantity] = {
    protein: 0 * U,
    imported: 0 * U,
    message: 0 * U,
    engaged: 0 * U,
    fragment: 0 * U,
    paired: 0 * U,
    substrate: 0 * U,
}
