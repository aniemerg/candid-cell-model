"""R-HSA-266089. Discoidal HDL takes up ABCG1-exposed membrane cholesterol.

PMID 15994327 (Vaughan and Oram 2005, human ABCG1 in BHK cells):
ABCG1 moves membrane cholesterol to cell-surface domains from which
HDL, but not lipid-depleted apoA-I, removes it. PMID 16902247
(Vaughan and Oram 2006): the lipidated particles that ABCA1 cells
make from apoA-I are efficient acceptors for cholesterol released
by ABCG1 or ABCG4 cells, drawn from the same oxidase-accessible
pool, and are converted to one cholesterol-rich population.

l04_apoa1_ppara ends at the ABCA1 product, apoA-I with
phosphatidylcholine and cholesterol, and counts no later step.
l08_abcg1 and l06_abcg4 hand their exposed cholesterol only to the
generic offered HDL. Connect the two. One nascent particle takes
one exposed cholesterol from either transporter and becomes a
cholesterol-rich nascent particle. Lipid-poor apoA-I is not an
acceptor, as measured.

The contested partner is exposed cholesterol. Offered HDL captures
it and uncaptured sterol relaxes back to the surface, so nascent
particles lower both. When exposed sterol is plentiful the nascent
particles run out instead, and ABCA1 lipidation sets the pace.

One step of enrichment is counted per particle. Esterification by
LCAT, which would make spherical HDL, is not modeled, so the rich
particle stays outside and does not join offered HDL.

Compare HDL cholesterol tracer and surface cholesterol at equal
ABCG1 and HDL across ABCA1 lipidation. A rich particle carries one
apoA-I, one phosphatidylcholine and two cholesterol. Implemented,
not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l04_apoa1_ppara import loaded as nascent
from runs.contributions.l06_abcg4 import exposed as abcg4_exposed
from runs.contributions.l08_abcg1 import exposed as abcg1_exposed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NascentEnrichment(Component):
    source = (
        "PMID 16902247 for acceptor identity and both transporters. "
        "No rate is transferred. Borrow the 1/(U T) capture of "
        "exposed sterol by HDL used in l08_abcg1 and l06_abcg4, so "
        "nascent and offered HDL compete on equal terms per unit. "
        "Assume one cholesterol per particle and no return."
    )
    acceptor: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    enriched: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    from_abcg1 = cycle(rate=capture * acceptor * first,
                       per_cycle=[move(1, acceptor, enriched), spend(1, first)],
                       publish_extent=True)
    from_abcg4 = cycle(rate=capture * acceptor * second,
                       per_cycle=[move(1, acceptor, enriched), spend(1, second)],
                       publish_extent=True)


rich = cell.stock(cytosol, "outside_cholesterol_rich_nascent_hdl", U)
parts: tuple[Component, ...] = (
    NascentEnrichment(acceptor=nascent, first=abcg1_exposed, second=abcg4_exposed,
                      enriched=rich).named("l08_nascent_hdl_enrichment"),
)
start: dict[Stock, Quantity] = {rich: 0 * U}
