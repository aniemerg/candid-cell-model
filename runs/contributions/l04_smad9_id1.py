"""PMC4274517. Id1 response element binding assays and BMP
reporters support occupancy by SMAD9 with lower transcriptional
activity than SMAD1. Transfer this direction to a conditional
human ID1 locus. Compare existing SMAD4-containing homotypic
R-Smad pairs only. Mixed SMAD1:SMAD9 species are unresolved.

Reserve up to 0.001 U background weight for this optional footprint.
At matched nuclear trimer totals vary SMAD9 fraction and follow
ID1 RNA and E47 left for CDH1. Include one SMAD4, two matching
R-Smads and four phosphates per occupied site. Assume rapid mRNA
export and nuclear import of translated inhibitor.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l07_smad as one, l07_smad9 as nine, l07_e47 as partner
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class IdFootprint(PromoterBinding):
    source = "Assume equal accessible-site capture at 1/(U T) and 2 T residence."


class IdResponse(Component):
    source = "Borrow MNT locus formula. Quarter efficacy is illustrative, not a measured ratio."
    first: Stock = reads_amount(U)
    ninth: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    relative = parameter(0.25, within=(0, 1))
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=ac.elongation.turnover * productive * (first + relative * ninth)
                        / (actb + aldh2 + 1 * U), publish_total=True)


site, first, ninth = (cell.stock(nucleus, key, U) for key in ("id1_bre", "id1_smad1_4", "id1_smad9_4"))
message, busy, inactive = (cell.stock(cytosol, key, U) for key in ("id1_mrna", "id1_ribosomes", "id1_inactive"))
parts: tuple[Component, ...] = (
    Access(pool=site).named("id1_bre_access"),
    Access(pool=nine.trimer).named("id1_smad9_access"),
    Access(pool=partner.inhibitor).named("id1_inhibitor_access"),
    *(IdFootprint(free=free, vacant=site, bound=held, opened=ac.opened, closed=ac.closed).named(label)
      for free, held, label in ((one.heterotrimer, first, "id1_smad1"), (nine.trimer, ninth, "id1_smad9"))),
    IdResponse(first=first, ninth=ninth, productive=ac.productive, actb=tx.actb_available,
               aldh2=tx.aldh2_available, message=message),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=partner.inhibitor).named("id1_translation"),
    tr.MessageDecay(message=message, inactive=inactive).named("id1_decay"),
    degradation(partner.inhibitor, 0.05 / T, source="Assume 20 T free lifetime, ten DNA residence intervals."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, first, ninth, message, busy, inactive)}
