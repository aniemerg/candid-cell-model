"""P50452 SERPINB8 and the shared convertase furin. The client this
factor acts on is active furin, and what changes is furin's
availability to everything that uses it: prodomain removal on
E-cadherin (l06_cdh1_cleavage, its owner), and the FURIN output that
the fibrillin accessory proteins, ADAMTS10, ADAMTSL4, ADAMTSL6, NOTCH1
S1 cleavage and the other convertase clients in this cell are compared
at. Less active furin means less of all of it.

Evidence and reading. The entry's own supported activity is GO:0010951,
negative regulation of endopeptidase activity, by direct assay (IDA,
PMID 8530382); the function lead names a desmosome role this cell
cannot follow. SERPINB8's documented protease client is furin, and
that is what is written here. Borrowed, not measured: the
identification of furin as the client for this serpin. Assumed: both
rates.

Mechanism. Serpins are suicide inhibitors: the protease cleaves the
reactive loop and is trapped in a covalent complex, so both molecules
leave the working pools together. This file therefore consumes one
SERPINB8 and one active furin per event rather than holding them
reversibly, and the complex is cleared slowly as a single species. The
first-order loss of free furin stays with its owner; this is a
mechanistic consumption beside it, as the ubiquitin routes are for
their clients.

Compartment bookkeeping. The entry places SERPINB8 in the cytoplasm
and furin acts in the secretory pathway. This cell indexes the active
convertase pool in cytosol, so the two meet there as a bookkeeping
convenience; no claim is made about where the complex forms. Off until
a SERPINB8 pulse is supplied.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SuicideInhibition(Component):
    source = (
        "PMID 8530382 gives the inhibitory activity, no rate. Assumed "
        "1/(U T) encounter, the scale this cell uses for inhibitor "
        "contacts, and 0.05/T clearance of the covalent complex, a "
        "20 T residence borrowed from the free-protein lifetimes "
        "nearby. Both molecules are consumed on trapping, so neither "
        "returns: that is what separates a serpin from a reversible "
        "inhibitor, and it is the point of writing it this way. The "
        "trapped pair is held as one species and retired by the "
        "shared first-order loss helper, so no protein returns."
    )
    inhibitor: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    trap = cycle(rate=capture * inhibitor * protease,
                 per_cycle=[spend(1, inhibitor), spend(1, protease), form(1, complex_pool)],
                 publish_extent=True)


# Owned here: SERPINB8 and the trapped complex. Active furin keeps its
# owner, l06_cdh1_cleavage,
# and its one policy there (golgi_active_furin_access), under which this
# trapping competes with every convertase client and with furin's own
# loss. SERPINB8 carries its own policy.
serpin = cell.stock(cytosol, "cytosolic_serpinb8", U)
trapped = cell.stock(cytosol, "serpinb8_furin_complex", U)
parts: tuple[Component, ...] = (
    SuicideInhibition(inhibitor=serpin, protease=furin,
                      complex_pool=trapped).named("l01_serpinb8_traps_furin"),
    Access(pool=serpin).named("l01_cytosolic_serpinb8_access"),
    degradation(trapped, 0.05 / T, source=(
        "Assume a 20 T residence for the covalent complex, borrowed from the "
        "free-protein lifetimes nearby. Neither partner comes back."
    )),
    synthesis(serpin, 0 * U / T, source=(
        "Optional SERPINB8 pulse, off by default. No Translation makes it "
        "yet. The hepatocyte total of 1.82e4 copies per cell in the entry is "
        "not an active cytosolic amount and is not converted to U."
    )),
    degradation(serpin, 0.05 / T, source=(
        "Assume a 20 T free lifetime. The loss of serpin that never meets a "
        "protease."
    )),
)
start: dict[Stock, Quantity] = {serpin: 0 * U, trapped: 0 * U}
