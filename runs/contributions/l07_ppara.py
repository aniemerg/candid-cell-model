"""New clock-induced PPARalpha enters the existing nuclear SUMO route.

R-HSA-5663156 and PMID 15500444. Borrow the positive mouse liver
response of the Ppara regulatory region to CLOCK:BMAL1. Use one
effective accessible footprint and the phosphorylated dimer selected
for l07_noct. Assume a hepatic context with permissive ligand and
RXR availability as in the effective l10_ppara response. Translation
completion lumps rapid import and acquisition of competence.

Reserve 0.001 U of residual promoter weight. At matched CLOCK and
SUMO supply compare absent and available sites. Follow receptor
partition, NCOR1 competition, PDK4 delivery and PDC phosphorylation.
Every occupied site holds one dimer. Count each completed chain once
among free, tagged and repressed receptor plus cumulative free loss.
Keep PDK4 control with its current owner. For the original closed
receptor pulse leave synthesis sites and retirement absent.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_clock import clock_bmal1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_ppara import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class PparaSite(PromoterBinding):
    source = "PMID 15500444. Borrow NOCT open-dependent 1/(U T) encounter and 2 T residence."


class PparaTranscript(MNTTemplate):
    source = "PMID 15500444. Assume one rapidly exported RNA per weighted completion."


vacant = cell.stock(nucleus, "ppara_clock_site", U)
bound = cell.stock(nucleus, "ppara_clock_bmal1", U)
message, inactive, engaged = (
    cell.stock(cytosol, "ppara_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, bound, message, inactive, engaged)}
loss = pt.degradation(receptor, 0 / T, source="Closed pulse. Borrow KLF15 0.1/T for sustained input.")
parts: tuple[Component, ...] = (
    PparaSite(free=clock_bmal1, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    PparaTranscript(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("ppara_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=receptor).named("translate_ppara"),
    RemodelerAccess(pool=receptor).named("ppara_free_access"),
    loss,
)
