"""PolyUb-PTEN finally reaches the proteasome the deubiquitinases race.

R-HSA-8850992 (Reactome release 99, Regulation of PTEN stability and
activity): the proteasome degrades polyubiquitinated PTEN, citing PMID
26183061, PMID 19473982, PMID 17218260 and PMID 22427670, the same works
that identify the ligases and the chain.

l09_stub1_pten builds PolyUb-PTEN with CHIP and l09_mkrn1_pten adds MKRN1,
while l09_pten_dub lets deubiquitinases strip the chain and return the
phosphatase. The tagged pool had no terminal fate, so it could only be
rescued. Add the missing end: the shared proteasome of l09_turnover captures
it and digests it in peptide equivalents.

So the tagged pool now has the race the papers describe, between rescue and
destruction, the proteasome gains another client, and PTEN lost this way no
longer returns to hydrolyse PIP3. Nothing is tagged until a ligase cohort is
supplied, so the default cell is unchanged.

The three ubiquitins that l09_stub1_pten counts travel with the client and
are not recovered, as elsewhere in this cell, which leaves the free pool
short by that much; the deubiquitinase route is the one that returns them.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_stub1_pten import tagged
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


busy, products = (
    cell.stock(cytosol, name, U)
    for name in ("proteasome_pten", "pten_peptide_equivalents")
)
# The tagged client keeps its declaration, start and policy in
# l09_stub1_pten, and the proteasome capacity its own in l09_turnover.
parts: tuple[Component, ...] = (
    Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_polyub_pten"),
    Process(bound=busy, free=free, products=products).named("l09_process_polyub_pten"),
    Access(pool=busy).named("l09_proteasome_pten_access"),
)
# Each occupied unit counts one PTEN with its three ubiquitins and one
# proteasome slot until the peptides are counted.
start: dict[Stock, Quantity] = {busy: 0 * U, products: 0 * U}
