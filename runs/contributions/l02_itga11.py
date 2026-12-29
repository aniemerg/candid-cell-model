"""R-HSA-216045. An optional mesenchymal alpha11beta1 receptor pool.

PMIDs 11518510 and 12496264 support interstitial collagen I contact.
Use preassembled heterodimers with one beta1 tail and one accessible
collagen trimer per contact, prior to oxidation or fragmentation.
Resolve only actin-coupled contacts, with reversible ICAP1 exclusion
of talin. Assume occupied collagen is unavailable to other consumers
over a contact lifetime. Buffer divalent ions and omit force.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l02_tenascin import TenascinContact
from runs.contributions.l12_krit1 import TalinAttachment, filament, icap, talin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaElevenInhibition(Component):
    source = (
        "Apply l12_krit1 beta1 1 T binding at unit ICAP1 and 1 T "
        "residence. Borrow 3/T free-tail access limit. Keep this "
        "receptor pulse separate from unresolved beta1 tails."
    )
    tail: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    access = share(tail, capacity=limit * tail, grant=proportional)
    block = cycle(rate=capture * tail * inhibitor,
                  per_cycle=[move(1, tail, blocked), spend(1, inhibitor)])
    expose = cycle(rate=release * blocked,
                   per_cycle=[move(1, blocked, tail), form(1, inhibitor)])


class AlphaElevenContact(TenascinContact):
    source = "Borrow alpha2beta1 unit contact and 2 T residence using l02_loxl4 collagen allocation."


receptor, blocked, engaged, adhesion = states = tuple(
    cell.stock(cytosol, "itga11_itgb1_" + label, U)
    for label in ("surface", "icap1", "talin", "talin_collagen_i")
)
parts: tuple[Component, ...] = (
    AlphaElevenInhibition(tail=receptor, inhibitor=icap, blocked=blocked),
    TalinAttachment(tracks=filament, tail=receptor, talin=talin, attached=engaged).named("alpha11beta1_talin"),
    AlphaElevenContact(site=collagen, engaged=engaged, adhesion=adhesion),
)
# At equal receptor and collagen vary KRIT1 and compare MMP1 demand.
# Include blocked in ICAP1 totals and both engaged and adhesion in
# talin totals. PMID 35579278 hepatocyte total alpha11 copies cannot
# establish the surface heterodimer pulse in this context.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
