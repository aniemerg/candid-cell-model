"""A soluble H3K9 cohort competes for shared SAM before deposition.

Q15047 IDA 430337, GO:0140948. Human HP1alpha-CAF1-SETDB1 complex
assays (PMC2727428) motivate H3K9 monomethylation before assembly.
Model an unmodified soluble substrate rather than treating all chromatin
as equally available. Lump CAF1 handoff with methylation. A competing
unmodified handoff supplies the K9 pool used by SAGA. Track K9 only,
averaging over the independent K4 and K27 states on the same cohort.

Move 1 U from l07_saga.k9_free into soluble to represent incoming tails
within the original 4 U. Supply 0.5 U SAGA donor. Compare active and
inactive SETDB1 at equal abundance via K9ac, BRD4 and K4me2. Include
soluble and me1 in the K9 balance. Omit further methylation here.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions.l07_kmt2a import sah, sam
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_saga import k9_free
from runs.nuclear_inventory import cell, nucleus


class K9Deposition(Component):
    source = (
        "Q15047 and PMC2727428. Borrow the KMT2A unit-input rate. "
        "At 4 U SAM and 1 U enzyme it competes with a 1 T mean "
        "unmodified handoff. Both are synthetic effective rates."
    )
    enzyme: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    unmodified: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    handoff = parameter(1 / T, nonnegative=True)
    methylate = cycle(
        rate=activity * enzyme * soluble * donor,
        per_cycle=[spend(1, soluble), spend(1, donor), form(1, modified), form(1, spent)],
        publish_extent=True,
    )
    deposit = flow(
        source=soluble, target=unmodified, rate=handoff * soluble, publish_total=True,
    )


setdb1 = cell.stock(nucleus, "active_setdb1_caf1", U)
soluble = cell.stock(nucleus, "soluble_h3k9_me0", U)
me1 = cell.stock(nucleus, "h3k9_me1", U)
start: dict[Stock, Quantity] = {setdb1: 1 * U, soluble: 0 * U, me1: 0 * U}
writer = K9Deposition(
    enzyme=setdb1, soluble=soluble, donor=sam, spent=sah, unmodified=k9_free, modified=me1,
)
parts: tuple[Component, ...] = (
    pt.synthesis(setdb1, 0.05 * U / T, source="Assume assembly balances initial loss."),
    pt.degradation(setdb1, 0.05 / T, source="Borrow KMT2A lifetime of 20 T."),
    RemodelerAccess(pool=soluble).named("soluble_k9_access"), writer,
)
