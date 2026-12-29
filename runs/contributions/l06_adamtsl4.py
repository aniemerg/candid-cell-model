"""Q6UY14. At matched FURIN output vary secreted ADAMTSL4 and compare
fibrillin-1 deposition, the alpha5 sites it exposes and the soluble
mature chains left for LTBP1 and ADAMTS10. A held complex contains
one ADAMTSL4 and one mature chain. Deposition lays down that chain
with its two contact counts, as in l05_fbn1, and returns ADAMTSL4.
No proteolysis: ADAMTSL4 has no catalytic domain.

Two kinds of evidence are kept apart. Demonstrated change: binding
to fibrillin-1 with faster microfibril deposition in culture, which
is the route modeled here. Physical interaction only: protease
binding (GO:0002020 IPI, PMID 16364318), with no change of either
partner's activity shown, so no rate is attached and it is left out,
which is an unknown and not a zero.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_fbn1 import mature, sites, amino
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_adamts10 import AssistedDeposition
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FibrillinCapture(TransContact):
    source = (
        "PMID 21989719 (Gabriel 2012, recombinant human ADAMTSL4 and "
        "cultured fibroblasts) ADAMTSL4 binds fibrillin-1 and sits on "
        "microfibrils. No affinity is taken from it. Assumed 1:1 "
        "capture of a soluble mature chain at the borrowed 1/(U T) "
        "matrix encounter with 2 T residence, as for ADAMTS10."
    )


class Adamtsl4Deposition(AssistedDeposition):
    source = (
        "PMID 21989719 accelerated fibrillin-1 microfibril biogenesis "
        "in fibroblast cultures, reported as more deposited fibrillin "
        "and not as a rate. Borrowed from l12_adamts10: 1/T on bound "
        "chains, twice the 0.5/T basal incorporation hazard, as a "
        "matched null between the two accessory proteins. No measured "
        "fold change is transferred. Fibroblast or ciliary epithelium "
        "context with permissive matrix."
    )


# Owned here: secreted ADAMTSL4 and its fibrillin-held form. The mature
# chain, alpha5 sites and amino sites keep their owners and the one
# policy on the chain (soluble_mature_fbn1_access in l06_ltbp1).
free = cell.stock(cytosol, "external_adamtsl4", U)
held = cell.stock(cytosol, "adamtsl4_mature_fbn1", U)
parts: tuple[Component, ...] = (
    FibrillinCapture(receptor=free, sites=mature, occupied=held).named("l06_adamtsl4_fbn1_capture"),
    Adamtsl4Deposition(held=held, partner=free, exposed=sites,
                       amino=amino).named("l06_adamtsl4_assisted_deposition"),
    Access(pool=free).named("l06_adamtsl4_free_access"),
    Access(pool=held).named("l06_adamtsl4_held_access"),
    synthesis(free, 0 * U / T, source="Optional secretion. No Translation makes ADAMTSL4 yet."),
    degradation(free, 0.05 / T, source="Borrow free proADAMTS10 20 T lifetime. Held form protected."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
