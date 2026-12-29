"""Follow an illustrative endogenous let-7 cohort to a loadable duplex.

Q9UPY3 GO:0031054 and GO:0016891. Human Dicer substrate studies
(PMIDs 20932845 and 38261114) motivate a pre-let-7 class and a distinct
enzyme-bound state. Pool family members and implicit cofactors. Assign
0.001 U of the background Pol II weight to this cohort. Resolve nuclear
processing and arrival in l04_lin28b. No binding specificity inferred
for other RNAs. Cleavage uses buffered water and metal, no ATP debit.
One hairpin yields a duplex and a discarded loop equivalent. Stop before
strand choice, without equating duplex abundance with mature guide action.

Use a 1/T encounter hazard at unit free enzyme, 1 T mean cleavage delay
and slower 10 T free-enzyme renewal. These are synthetic rates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, transcription as tx
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class HairpinSupply(mnt.MNTTemplate):
    source = "Assume background Pol II completion supplies a fixed fraction of pri-let-7."


class DicerProcessing(Component):
    source = "Q9UPY3. Count enzyme and precursor together until hydrolytic release."
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    duplex: Stock = reads_amount(U)
    loop: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    bind = cycle(
        rate=association * precursor * enzyme,
        per_cycle=[spend(1, precursor), spend(1, enzyme), form(1, complexed)],
    )
    cleave = cycle(
        rate=cleavage * complexed,
        per_cycle=[spend(1, complexed), form(1, enzyme), form(1, duplex), form(1, loop)],
        publish_extent=True,
    )


weight = cell.stock(nucleus, "let7_background_weight", U)
active = cell.stock(cytosol, "active_dicer1", U)
primary = cell.stock(nucleus, "pri_let7", U)
precursor = cell.stock(cytosol, "pre_let7", U)
bound = cell.stock(cytosol, "dicer1_pre_let7", U)
duplex = cell.stock(cytosol, "let7_duplex", U)
loop = cell.stock(cytosol, "let7_discarded_loop", U)
supply = HairpinSupply(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=weight, message=primary,
)
processing = DicerProcessing(enzyme=active, precursor=precursor, complexed=bound, duplex=duplex, loop=loop)
parts: tuple[Component, ...] = (
    supply, processing,
    synthesis(active, 0.1 * U / T, source="Effective cytosolic DICER1 synthesis."),
    degradation(active, 0.1 / T, source="Assume turnover of free DICER1 only."),
)
start: dict[Stock, Quantity] = {
    weight: 0.001 * U, primary: 0 * U, active: 1 * U, precursor: 0 * U, bound: 0 * U, duplex: 0 * U, loop: 0 * U,
}
