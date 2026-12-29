"""P20265. PMID 29549646 reports human POU3F2 binding and positive
NTF3 promoter activity in a neuronal differentiation model. Select
a constitutive secretion context with permissive folding, without
BDNF heterodimers (hippocampal neuron study PMID 10818141). Couple
the existing TrkC ligand compartment only in a responsive setting.
No general inference about differentiation or receptor expression.

Allocate 0.001 U accessible weight and vary nuclear POU3F2 with
no starting ligand. Follow Sec61, FURIN availability and TrkC-PLC
recruitment. Each occupied site holds a competent POU3F2 unit.
Track one translated chain through signal removal, COPII and
prodomain release, then two per dimer including occupied receptors.
Pair after processing for accounting without inferring folding order.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions import l07_serpine1 as er, l11_progdnf as golgi
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l06_ntrk3 import ligand
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NtfSite(PromoterBinding):
    source = "Borrow AVP accessible binding 1/(U T) and 2 T residence."


class NtfOutput(MNTTemplate):
    source = "Assume one rapidly exported message per occupied Pol II completion."


class NtProcessing(golgi.GdnfProcessing):
    source = "PMID 10818141. Borrow pro-GDNF FURIN capture 1/(U T), cleavage 0.5/T. Water buffered."


class NtPair(golgi.GdnfPairing):
    source = "Borrow mature GDNF pairing 1/(U T). Assume constitutive delivery to extracellular bath."


factor, vacant, bound = (
    cell.stock(nucleus, key, U) for key in ("available_pou3f2", "ntf3_vacant", "ntf3_pou3f2")
)
states = tuple(cell.stock(cytosol, "ntf3_" + key, U) for key in (
    "mrna", "inactive", "ribosomes", "targeted", "sec61", "signal", "er", "copii",
    "outbound", "golgi", "furin", "mature", "prodomain", "dimer",
))
(message, inactive, engaged, cargo, occupied, signal, processed, loaded,
 outbound, pro, held, mature, peptide, dimer) = states
parts: tuple[Component, ...] = (
    NtfSite(free=factor, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    NtfOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("ntf3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cargo).named("translate_ntf3"),
    er.PaiTransit(cargo=cargo, channel=er.er.site, occupied=occupied, enzyme=er.er.active,
                  processed=processed, signal=signal).named("ntf3_transit"),
    golgi.Budding(cargo=processed, capacity=golgi.free, loaded=loaded,
                  outbound=outbound, arrived=pro).named("ntf3_export"),
    NtProcessing(enzyme=golgi.furin, precursor=pro, held=held, mature=mature, peptide=peptide, turnover=0.5 / T),
    NtPair(chain=mature, dimer=dimer),
    golgi.SurfaceDelivery(arrived=dimer, exposed=ligand).named("ntf3_secretion"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, vacant, bound, *states)}
