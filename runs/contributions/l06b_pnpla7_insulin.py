"""What limits ER PNPLA7 lysophospholipase: its own insulin-regulated
supply, not its substrate.

R-HSA-8847912 (PNPLA7 hydrolyses LysoPtdCho) is already implemented in
l11_pnpla7, which reuses the l12_pnpla6 LPC, GPC and fatty acid pools and
runs the hydrolysis itself. The event is not reimplemented here. The
distinct step this module adds is the one the event's own first reference
measures: PNPLA7 abundance is set by nutritional and insulin state.

PMID 18086666 (Kienesberger 2008, J Biol Chem 283:5908, identification of
the insulin-regulated NTE-related esterase now called PNPLA7) found the
transcript strongly induced by fasting and suppressed on refeeding, and
suppressed by insulin in cultured cells, with the purified enzyme acting
as a lysophospholipase. PMID 16799181 (Kienesberger 2006) characterised
the esterase activity. The regulation is measured at the transcript and
protein level, in mouse tissue and in cultured cells; the direction of
the insulin effect is what is borrowed, not a human rate.

l11_pnpla7 left supply as a fixed 0 U/T "optional muscle ER input with no
ongoing translation", which made the enzyme a pulse the rest of the cell
could not influence. That fixed amount absorbed exactly this regulation.
Supply now has one owner, this module, and l11_pnpla7 keeps the only
loss; its synthesis line is removed in the same commit so no stock
carries two effective supplies. No Translation makes PNPLA7 anywhere in
this cell, so effective supply still lumps transcription, translation and
ER membrane insertion.

Insulin state is read from the active AKT2 the insulin arm already
maintains (l11_ins_akt2, via l11_c2cd5), the same handle l08_nhe1 uses
for insulin-dependent Ser648 marking. Using active AKT2 as the insulin
readout is an assumption of convenience: Kienesberger 2008 did not place
the suppression downstream of Akt, and the step is transcriptional, so
no kinase reaction is written here and no ATP is debited.

What another component sees: fasting-like conditions (little active AKT2)
raise ER PNPLA7, so more LPC is converted to glycerophosphocholine and
free fatty acid in the shared l12_pnpla6 pools. GPC is what GPCPD1
consumes to recover choline (l01_gpcpd1), and the released acid joins the
shared fatty acid pool, so choline-dependent work downstream and the
competing LPC re-acylation routes both respond. Insulin reverses it.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs.contributions import l11_pnpla7 as p7
from runs.contributions.l11_ins_akt2 import akt2


class InsulinSuppressedSupply(Component):
    source = (
        "PMID 18086666: fasting induces and insulin suppresses the "
        "transcript. Assumed saturable suppression, half-maximal at 1 U "
        "active AKT2, the same reference scale l08_nhe1 uses for the "
        "kinase; no dose response in U is available. Assumed 0.02 U/T "
        "fasting supply, which balances the 0.02/T loss l11_pnpla7 "
        "borrows from PNPLA6 at 1 U enzyme, so unstimulated cells hold "
        "about 1 U and a full insulin signal halves the steady amount "
        "rather than clearing it. Suppression is incomplete in the "
        "measurement, so no form reaching zero is used. The denominator "
        "cannot empty: it carries the 1 U scale. Transcription, "
        "translation and ER insertion are all lumped into this rate."
    )
    protein: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    fasting_supply = parameter(0.02 * U / T, nonnegative=True)
    half_suppression = parameter(1 * U, nonnegative=True)
    produce = flow(
        source=external("implicit_protein_supply"),
        target=protein,
        rate=fasting_supply * half_suppression / (half_suppression + kinase),
        publish_total=True,
    )


parts: tuple[Component, ...] = (
    InsulinSuppressedSupply(protein=p7.active, kinase=akt2).named("l06b_pnpla7_insulin_supply"),
)
# p7.active is declared, started and retired in l11_pnpla7. This module
# declares no stock. It adds no allocation policy either: retirement is
# still that pool's only demand, since the hydrolysis reads the catalyst
# without consuming it. Compare GPC and free fatty acid accumulation, and the
# choline GPCPD1 recovers, with active AKT2 held at zero against a full
# insulin signal at matched LPC supply.
start: dict[Stock, Quantity] = {}
