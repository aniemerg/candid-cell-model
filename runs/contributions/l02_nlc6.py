"""RHEA:62548, O60512 PMID 9405390. B4GALT3 provides a second
route from the terminal GlcNAc of nLc5Cer to nLc6Cer. Select the
Golgi-bound isoform. B4GALT4 in l06_abo_nlc6 remains an independent
acceptor route. No new supply of either lipid.

Vary B3GNT5 product at fixed UDP-Gal and compare free B4GALT3 for
N-glycan antennae and FUT1 use of nLc6. Each committed intermediate
holds one nLc5Cer, one UDP-Gal and one B4GALT3 until beta1,4 transfer
releases one UDP and returns the enzyme. Buffer metal and protons.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_b4galt3 import AntennaCommitment, LipidSiteAccess, b4galt3
from runs.contributions.l06_abo_nlc6 import nlc5, nlc6, gal, udp, golgi_stock


class NeolactoExtension(AntennaCommitment):
    source = "Match B4GALT3 glycoprotein commitment at unit donor and site and 1 T processing."


held = golgi_stock("b4galt3_udp_gal_nlc5cer")
parts: tuple[Component, ...] = (
    LipidSiteAccess(lipid=nlc5).named("nlc5cer_access"),
    NeolactoExtension(catalyst=b4galt3, acceptor=nlc5, donor=gal, ternary=held,
                      lacnac=nlc6, nucleotide=udp),
)
start: dict[Stock, Quantity] = {held: 0 * U}
