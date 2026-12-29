"""One airway GRHL2 homodimer can recruit unused MCIDAS capacity.

R-HSA-9945553. Select the GRHL2 homodimer among GRHL alternatives.
PMC4639861 identifies GRHL2 regulatory sites and reduced Mcidas
expression in mouse airway organoids. Treat positive regulation as
conditional in human airway cells. Assume one effective regulatory
element distinct from GMNC binding. Only the GMNC-free promoter
fraction can gain output here, with rapid independent occupancy.
No extra promoter copies, message translation or E2F supply.

Compare 0 and 0.5 U GRHL2 chains at low initial GMNC and positive
free E2F4-DP1. Follow MCIDAS translation then DEUP1 activation.
Count two chains per free and bound dimer. Element total is 0.001 U.
With full occupancy the combined transcription weight is capped at
the existing MCIDAS promoter total. At full GMNC occupancy this
route contributes nothing further.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, reads_amount
from runs import accessibility as ac
from runs.contributions import l07_gmnc as g, transcription as tx
from runs.contributions.l07_gmnc_pair import GmncDimer
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Grhl2Pair(GmncDimer):
    source = "R-HSA-9945553. Borrow 1/(U T) association and 2 T free dimer residence from GMNC."


class Grhl2Output(g.McidasOutput):
    source = "PMC4639861. Assume full activation at complete regulatory element occupancy."
    element: Stock = reads_amount(U)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=g.McidasOutput.message,
        rate=ac.elongation.turnover * g.McidasOutput.productive * g.McidasOutput.available
        / (g.McidasOutput.actb + g.McidasOutput.aldh2 + 1 * U) * element / (0.001 * U),
        publish_total=True,
    )


chain = cell.stock(nucleus, "grhl2_chain", U)
dimer = cell.stock(nucleus, "grhl2_homodimer", U)
element = cell.stock(nucleus, "mcidas_grhl2_element", U)
bound = cell.stock(nucleus, "mcidas_bound_grhl2", U)
parts: tuple[Component, ...] = (
    synthesis(chain, 0 * U / T, source="Optional airway GRHL2 pulse."),
    degradation(chain, 0.1 / T, source="Borrow 10 T lifetime for free chains from GMNC."),
    g.RemodelerAccess(pool=chain).named("grhl2_chain_access"),
    Grhl2Pair(chain=chain, pair=dimer),
    g.RemodelerAccess(pool=dimer).named("grhl2_dimer_access"),
    g.McidasDock(free=dimer, vacant=element, bound=bound, opened=ac.opened,
                 closed=ac.closed).named("grhl2_mcidas_dock"),
    Grhl2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=g.site, element=bound, message=g.message),
)
start: dict[Stock, Quantity] = {chain: 0 * U, dimer: 0 * U, element: 0.001 * U, bound: 0 * U}
