"""R-HSA-9932070. One conditional CLOCK template shared by RORs and REV-ERBα.

PMC3370274 reports roughly threefold RAI1 response in a short CLOCK
enhancer reporter. Borrow the ratio only, treating unenhanced ROR-bound
templates as one third productive and saturating RAI1 as fully productive.
Assume rapid, dilute enhancer occupancy independent of ROR isoform.
No extra transcription budget. Compare nascent CLOCK and subsequent
CDK5 substrate at equal ROR occupancy with and without RAI1.

RORγ1 competes for the same PGC-1α/NRIP1 sets as RORA. Assume the
paired REV-ERBα footprint of ARNTL for the repressed state, requiring
two heme-loaded receptors and one NCOR1. Only use in the optional
CLOCK promoter context. No evidence here for a physical RAI1-ROR complex.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import accessibility as ac
from runs.contributions import l07_clock_rore as cr, l07_nr1d1 as rev, transcription as tx
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_rorc import rorc
from runs.contributions.l07_srebf1 import ReceptorExchange, cofactors
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class EnhancerResponse(Component):
    source = "PMC3370274. Assume 1 U RAI1 half activation like the CLOCK family scale."
    factor: Stock = reads_amount(U)
    output: Flow = reads_flow(U / T)
    half = parameter(1 * U, within=(0.0001, 1000))
    enhance = control(target=output, replace=output.baseline * (1 + 2 * factor / (factor + half)) / 3)


rai1 = cell.stock(nucleus, "nuclear_rai1", U)
sets = cell.stock(nucleus, "rorc_pgc1a_nrip1_sets", U)
occupied = cell.stock(nucleus, "clock_rore_rorc_sets", U)
blocked = cell.stock(nucleus, "clock_rore_two_holo_nr1d1_ncor1", U)
alpha, = (p for p in cr.parts if isinstance(p, cr.ClockMessage))
gamma = cr.ClockMessage(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                        available=occupied, message=cr.message).named("clock_from_rorc")
parts: tuple[Component, ...] = (
    synthesis(rai1, 0.1 * U / T, source="Assume basal 1 U nuclear RAI1 replaced in 10 T."),
    degradation(rai1, 0.1 / T, source="Borrow free BMAL1 lifetime."),
    ReceptorExchange(scaffold=rorc, partner=cofactors, assembled=sets).named("free_rorc_sets"),
    RemodelerAccess(pool=sets).named("rorc_sets_access"),
    RemodelerAccess(pool=cr.site).named("clock_rore_access"),
    cr.ClockDock(free=sets, vacant=cr.site, bound=occupied, opened=ac.opened, closed=ac.closed).named("clock_rorc"),
    rev.RevSilencing(holo=rev.loaded, corepressor=rev.ncor, promoter=cr.site, blocked=blocked).named("clock_rev"),
    gamma,
    EnhancerResponse(factor=rai1, output=alpha.transcribe).named("rai1_clock_alpha"),
    EnhancerResponse(factor=rai1, output=gamma.transcribe).named("rai1_clock_gamma"),
)
start: dict[Stock, Quantity] = {rai1: 1 * U, sets: 0 * U, occupied: 0 * U, blocked: 0 * U}
