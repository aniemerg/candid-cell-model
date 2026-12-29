"""Raise hormone-sensitive lipase delivery from a PPARG:RXRA site.

R-HSA-9859223. PMID 16380219 profiled primary human adipocytes during
differentiation and after PPARgamma knockdown to find PPARgamma
responsive genes, and Reactome cites it for LIPE. PMID 24368734
supports MLL4 at PPARgamma-bound enhancers with partial MLL3
redundancy. Borrow direction only, with no fold change.

Reuse the l04_acsl1_pparg form: one element binds the
PPARgamma2:RXRalpha pair, then holds one assembled KMT2D or KMT2C WRAD
complex standing for the ASCOM core, and only that state is
productive. The other listed subunits are implicit.

l01_lipe owns one effective supply of active enzyme. Scale that
supply with induced message and add no second source. The twofold
ceiling and 0.001 U midpoint are borrowed from the NQO1 response and
assumed. The effective supply still absorbs translation, droplet
targeting and the activating phosphorylation state.

More LIPE speeds diacylglycerol and monoacylglycerol hydrolysis, so
palmitate, oleate and glycerol release rise and ACSL1 and glycerol
kinase see more substrate. Compare a PPARgamma2 pulse at fixed
diacylglycerol. Follow the pair left for ELOVL3 and ACSL1 elements
and WRAD complexes left for H3K4 methylation. Implemented without a
run.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions import l01_lipe as target
from runs.contributions.l04_acsl1_pparg import ascom_message
from runs.contributions.l07_chd6 import NqoSupply


class LipaseResponse(NqoSupply):
    source = "Borrow the NQO1 0.001 U half-response and doubling limit for effective LIPE delivery."


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ascom_message("lipe")
parts += (LipaseResponse(supply=target.supply.produce, message=message).named("l04_lipe_pparg_induction"),)
