"""NPAS2 induction competes for RORA, p300 and then nuclear BMAL1.

R-HSA-5663246 and PMID 24196956, mammalian Npas2 promoter studies.
Resolve one effective RORE and assume the RORA set already available
to ARNTL can also engage this promoter. Its other partners travel as
passengers. Borrow the same accessibility, p300 exchange and 0.001 U
background Pol II assignment. Use a supplied NPAS2 promoter cohort.

Each coactivated promoter holds one RORA set and p300. Translation
feeds one nuclear chain per ribosome completion. Count BMAL1 in either
NPAS2 or CLOCK complexes. The resulting reduction in free BMAL1 limits
new CLOCK pairing and its specific DBP route. No assumption of identical
target sets or a net circadian effect across the two activators.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_arntl as bm, transcription as tx, translation as tr
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Npas2Site(bm.ROREBinding):
    source = "PMC3868767. Borrow RORA engagement and 2 T residence from ARNTL."


class Npas2Coactivation(bm.RORCoactivation):
    source = "R-HSA-5663246. Assume p300 1/(U T) capture and 0.5/T release."


class Npas2Transcript(bm.ArntlOutput):
    source = "PMID 24196956. Assume rapid export of the RORA and EP300-dependent increment."


class Npas2Pairing(bm.ClockPairing):
    source = "PMC3868767. Assume the CLOCK 1 T unit-partner pairing scale and stable heterodimer."


site, bound, active, factor, pair = (cell.stock(nucleus, name, U) for name in (
    "npas2_rore", "npas2_rora", "npas2_rora_p300", "free_npas2", "npas2_bmal1",
))
message, inactive, engaged = (cell.stock(cytosol, name, U) for name in (
    "npas2_mrna", "inactive_npas2_mrna", "npas2_ribosomes",
))
parts: tuple[Component, ...] = (
    Npas2Site(free=bm.partners, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=bound).named("npas2_rora_access"),
    # RORA here and heme-loaded REV-ERBα in l04_npas2_inputs draw on the vacant RORE.
    RemodelerAccess(pool=site).named("npas2_rore_access"),
    Npas2Coactivation(available=p300, complex_site=bound, recruited=active),
    Npas2Transcript(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=active, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("npas2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=factor).named("translate_npas2"),
    Npas2Pairing(clock=factor, arntl=bm.arntl, pair=pair),
    RemodelerAccess(pool=factor).named("npas2_access"),
    degradation(factor, 0.1 / T, source="Borrow free BMAL1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, bound, active, factor, pair, message, inactive, engaged)}
