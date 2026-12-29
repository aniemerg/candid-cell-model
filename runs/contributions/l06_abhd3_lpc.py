"""R-HSA-5694485, ABHD3 hydrolyses a medium-chain LPC to
glycerophosphocholine. l10_abhd3 cut the sn-1 C14 chain off an ER PC
cohort and left 2-acyl LPC, which nothing then consumed: l12_pnpla6
runs the second deacylation on its own separate LPC pool, and the
retinol modules only read this one. This gives that lysolipid the
second cut, so the chain from PC runs through to choline.

What limits the step: accessible ABHD3, which this cell now shares
between three substrates, the ER PC of l10_abhd3, the inner-leaflet PE
of l06_abhd3_pe and this lysolipid; and the lysolipid itself, made by
the first cut. How the product is used next: glycerophosphocholine is
the pool PNPLA6 fills and GPCPD1 empties (l01_gpcpd1), giving free
choline for CHKA and the mitochondrial carrier and glycerol 3-phosphate
for the acyltransferases, so a whole PC molecule ends as two free acids
plus those two pieces. The released sn-2 chain joins the free linoleate
of l03_linoleate_cpt, matching the 18:2 sn-2 position l10_abhd3 chose,
where carnitine transfer and ER activation take it.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_linoleate_cpt import acid as linoleate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_abhd3 import active
from runs.contributions.l11_rbp1 import lpc
from runs.contributions.l12_pnpla6 import gpc


class LysoPcHydrolysis(Component):
    source = (
        "R-HSA-5694485 with PMID 21926997 and PMID 23328280 as its "
        "references, as recalled and not re-read here: ABHD3 acts on "
        "medium-chain phosphatidylcholine and on the lysophospholipid "
        "that step leaves, with myristoyl species preferred. No rate "
        "is reported. Borrowed: the 0.5/(U T) activity and 2 T wait of "
        "the PC cut in l10_abhd3, so both cuts by this enzyme have the "
        "same scale, and the full eligibility that module assumes for "
        "its own supplied cohort. Assumed: the whole 2-acyl lysolipid "
        "pool is eligible, the released chain is the 18:2 that module "
        "put at sn-2, the enzyme is retained, and water and protons "
        "are buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * enzyme * substrate,
                      per_cycle=[spend(1, substrate), form(1, head), form(1, acid)],
                      publish_extent=True)


# No new stock. The enzyme keeps its owner (l10_abhd3), the lysolipid
# keeps l11_rbp1, where the retinyl ester route and the first cut only
# fill it, so this is its first consumer and it needs no policy yet,
# glycerophosphocholine keeps l12_pnpla6 and free linoleate keeps
# l03_linoleate_cpt.
parts: tuple[Component, ...] = (
    LysoPcHydrolysis(enzyme=active, substrate=lpc, head=gpc,
                     acid=linoleate).named("l06_abhd3_lpc_hydrolysis"),
)
start: dict[Stock, Quantity] = {}
