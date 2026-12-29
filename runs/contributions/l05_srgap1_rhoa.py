"""Q7Z6B7 SRGAP1. The mobile GAP that SLIT2 does not hold still meets
RhoA, so recruitment to ROBO1 trades a RhoA reset for a CDC42 reset.

UniProt Q7Z6B7: GAP for RhoA and CDC42; SLIT2, probably through
ROBO1, increases the SRGAP1-ROBO1 interaction and inactivates CDC42.
PMID 11672528 (Wong et al., Cell 2001; purified GAP domain and
cultured cells): srGAP1 stimulates GTP hydrolysis on CDC42 and RhoA
and not RAC1 in vitro, while SLIT lowers active CDC42 in cells
without lowering active RhoA. PMID 19807924 is the second entry
reference.

Already in the cell: l01_robo1 recruits mobile SRGAP1 to
SLIT2-occupied ROBO1 and resets CDC42 by the recruited increment
only. Step added: the mobile, unrecruited SRGAP1 of that file
captures one membrane RhoA-GTP of l02_arhgap18 and returns RhoA-GDP,
one phosphate and the GAP. Partner recruited: SRGAP1 itself, to
ROBO1. Second signaling step: every SRGAP1 held on ROBO1 is one
fewer for RhoA, so SLIT2 lowers CDC42-GTP and spares RhoA-GTP for
ROCK and the other RhoA readers, and SRGAP1 held on RhoA is briefly
unavailable to ROBO1. With a SRGAP1 pulse, ROBO1 and an active RhoA
cohort supplied, vary SLIT2 and compare CDC42-GTP, RhoA-GTP and ROCK
targets. SRGAP1 is conserved over mobile + ROBO1-held + RhoA-held
apart from supply and loss. RhoA is conserved, GTP to GDP with one
phosphate per reset.

Assumed: that the two activities divide by location, with the
receptor-held GAP facing CDC42 and the mobile GAP carrying the RhoA
activity, is one reading of the in-vitro and in-cell results above
and is a hypothesis. No rate is taken from the assays. Mobile-GAP
action on CDC42 stays out as in l01_robo1, not set to zero by
evidence. Neuronal context, off without the optional SRGAP1 supply
of l01_robo1. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_robo1 import gap
from runs.contributions.l02_arhgap18 import membrane, signal
from runs.contributions.l05_arhgap19 import CorticalEncounter
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MobileSrgapRhoReset(CorticalEncounter):
    source = (
        "PMID 11672528 for RhoA as an in-vitro substrate. Borrow the "
        "ARHGAP19 encounter: capture 2/(U T), escape and catalysis "
        "1/T, the ARHGAP18 dilute slope of 1/(U T). One RhoA per GAP. "
        "A held unit is GTP-loaded and unavailable to effectors, and "
        "its GAP is unavailable to ROBO1."
    )


engaged = cell.stock(cytosol, "srgap1_rhoa_gtp", U)
parts: tuple[Component, ...] = (
    MobileSrgapRhoReset(available=gap, rho=signal, held=engaged, resting=membrane,
                        pi=phosphate_c).named("l05_srgap1_rhoa_reset"),
    # Escape and hydrolysis both draw on the held unit. Mobile SRGAP1
    # and membrane RhoA-GTP keep their owners' policies.
    Access(pool=engaged).named("l05_srgap1_rhoa_access"),
)
start: dict[Stock, Quantity] = {engaged: 0 * U}
