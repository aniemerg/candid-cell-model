"""Q13351. PMC3463598 supports KLF1-dependent activation
of the erythroid Alad promoter in murine cells. Transfer direction
only to a permissive nucleated human erythroblast with GATA1 and
partners available. Allocate up to 0.001 U of background template
weight for the optional erythroid increment. Treat l11_tspo2 supply
as constitutive only, excluding this increment. That module owns
all mature loss. Compare endogenous ALA condensation and shared
ribosome use. No expression inferred in mature erythrocytes.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_tspo2 import alad
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class KlfBinding(PromoterBinding):
    source = "One KLF1 per open site. Borrow 1/(U T) binding and 2 T residence from NKX2-8."


class AladTranscription(MNTTemplate):
    source = "Use MNT template allocation with rapid processing and export for occupied sites."


class AladMaturation(Component):
    source = (
        "P13716 zinc-dependent octamer. Count subunits as in "
        "l11_tspo2, eight per completed octamer. Assume buffered "
        "zinc and rapid pairing after a 1 T folding delay."
    )
    nascent: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    folding = parameter(1 / T, nonnegative=True)
    mature = flow(source=nascent, target=assembled, rate=folding * nascent)


factor, vacant, held = (cell.stock(nucleus, name, U) for name in (
    "nuclear_klf1", "erythroid_alad_promoter", "klf1_alad_promoter",
))
message, inactive, engaged, nascent = (cell.stock(cytosol, "erythroid_alad_" + name, U)
                                      for name in ("mrna", "inactive_mrna", "80s", "nascent"))
parts: tuple[Component, ...] = (
    KlfBinding(free=factor, vacant=vacant, bound=held, opened=ac.opened, closed=ac.closed),
    AladTranscription(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      available=held, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("erythroid_alad_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=nascent).named("translate_alad"),
    AladMaturation(nascent=nascent, assembled=alad),
    Access(pool=factor).named("klf1_access"),
    synthesis(factor, 0 * U / T, source="Optional nuclear KLF1 pulse."),
    degradation(factor, 0.1 / T, source="Borrow 10 T free lifetime from MNT."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (factor, vacant, held, message, inactive, engaged, nascent)
}
