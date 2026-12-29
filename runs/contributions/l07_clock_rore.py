"""RORA-dependent CLOCK supply can compete with ARNTL and NPAS2.

R-HSA-9932081, mouse inference. Choose RORA with the existing NRIP1
and PPARGC1A set. PMID 12377782 concerns REV-ERBalpha, so restrict
the inferred CLOCK response to an explicitly supplied promoter pulse.

Translation supplies the same cytosolic chain available to unmodified
BMAL1 and CRY. PMC3873547 supports CDK5-p35 phosphorylation at T451
and T461 with enhanced activator function. Select that high-activity
route for this incremental cohort. Resolve phosphate number without
specifying order. After two transfers await BMAL1-dependent import to
the existing CLOCK stock. Other CLOCK sources remain outside this pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_arntl as bm, transcription as tx, translation as tr
from runs.contributions.l01_dcx import kinase
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, atp_c, adp_c
from runs.contributions.l07_cry_stabilize import clock
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ClockDock(bm.ROREBinding):
    source = "R-HSA-9932081. Borrow ARNTL 1/(U T) open-dependent binding and 2 T residence."


class ClockMessage(bm.ArntlOutput):
    source = "Assume 0.001 U background promoter allocation with rapid processing and export."


class ClockPriming(CadherinTailTransfer):
    source = "PMC3873547. Borrow CK2 1/T per mark at unit kinase with 1 U ATP half-response."


competent = cell.stock(cytosol, "cytosolic_t451_t461_clock", U)
site = cell.stock(nucleus, "clock_rore", U)
bound = cell.stock(nucleus, "clock_rore_rora_sets", U)
message, inactive, engaged, primed = (cell.stock(cytosol, name, U) for name in (
    "clock_mrna", "inactive_clock_mrna", "clock_ribosomes", "clock_one_cdk5_phosphate",
))
parts: tuple[Component, ...] = (
    ClockDock(free=bm.partners, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    ClockMessage(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("clock_rore_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=clock).named("translate_clock"),
    RemodelerAccess(pool=clock).named("cytosolic_clock_access"),
    ClockPriming(kinase=kinase, before=clock, after=primed, atp=atp_c, adp=adp_c).named("clock_cdk5_first"),
    ClockPriming(kinase=kinase, before=primed, after=competent, atp=atp_c, adp=adp_c).named("clock_cdk5_second"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, bound, message, inactive, engaged, primed, competent)}
