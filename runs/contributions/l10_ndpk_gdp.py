"""Bulk guanylate exchange on the mobile NDPK pool ties GTP to adenylates.

Reactome R-HSA-482619, cytosol. NME1, NME2 and NME3 stay pooled in
the existing mobile NDPK stock. PMID 11277919 found NDPK-C kinetics
similar to A and B, with mixed hexamers. The uridine, cytidine,
inosine and deoxy pairs already use that pool. Free GDP was charged
only by pyruvate kinase and by NME1 docked at coated pits. Add the
bulk guanine pair, the best substrate of the human enzyme.

Limits. Mobile NDPK, which pits and the other pairs also draw on,
free GDP released by GTPase cycles, and the ATP to free ADP ratio.
Next uses. Recharged GTP returns to sGC, eIF2 reloading and the
GTPases. GDP taken here is withheld from RNR reduction to dGDP and
from pyruvate kinase, exchanging PEP demand for ATP demand. When ATP
falls or ADP rises the return route lowers GTP.

Each event preserves ATP + ADP and GTP + GDP. With the default 1 U
ATP, 2 U ADP and 1 U GTP the pair settles near GTP:GDP of 10, so
about 0.09 U GDP appears at rest. Follow GTP, GDP and dGDP output at
0 and 1 U mobile NDPK or after an ATP drop. Implemented from the
equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_glycan import kinase
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_ndpk_dt import NdpKinaseReturn


class GuanylateExchange(NdpKinaseReturn):
    source = (
        "R-HSA-482619. PMID 9488696, transient kinetics of human NDPK. "
        "Second-order constants for phosphorylation by natural NTPs span "
        "0.7 to 13 per micromolar per second, highest for guanine, then "
        "adenine, lowest for cytosine. Measured in vitro. The ranking is "
        "used, not the magnitude. Assume 2/(U U T), twice the cytidine "
        "pair of l10_ndpk_cdp, in the same low occupancy form with the "
        "histidyl phosphate intermediate implicit and Mg buffered."
    )


# Unit equilibrium quotient on free nucleotides. Most cellular ADP is bound.
# Veech et al. 1979, J Biol Chem 254:6538, rat tissues, put free cytosolic
# ADP at a few percent of the measured total. Borrow that as an assumed
# 0.05 free share of the ADP stock, applied to the return direction only.
# The sibling pairs still use the whole ADP stock. Revisit them together
# when a result depends on the adenylate ratio.
# Return coefficient 0.1/(U U T) is the forward 2/(U U T) times that share.
parts: tuple[Component, ...] = (
    GuanylateExchange(mobile=kinase, donor=atp_c, spent=adp_c, acceptor=gdp, product=gtp,
                      efficiency=2 / (U * U * T)).named("l10_ndpk_charge_gdp"),
    GuanylateExchange(mobile=kinase, donor=gtp, spent=gdp, acceptor=adp_c, product=atp_c,
                      efficiency=0.1 / (U * U * T)).named("l10_ndpk_return_gtp"),
)
start: dict[Stock, Quantity] = {}
