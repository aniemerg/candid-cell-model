"""Q5UE93. Class IB PI3K, which the cell lacked. At matched free
G-beta-gamma and HRAS-GTP vary the p87-p110-gamma dimer and compare
PIP3 made and the beta-gamma left to rejoin G-alpha. PIK3R6 (p87,
also p84) is the regulatory subunit that keeps p110-gamma and takes
it to free G-beta-gamma at the membrane. The docked dimer then needs
RAS-GTP to turn PI(4,5)P2 into PIP3, one ATP each. A docked unit is
one dimer and one beta-gamma, both returned on release. The kinase
is retained through every turnover. Myeloid or cardiac context,
conditional on the dimer supply.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_hras import on as ras_gtp
from runs.contributions.l06_tek import pip3, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaGammaDock(TransContact):
    source = (
        "UniProt Q5UE93, regulatory subunit of the PI3K gamma "
        "complex. Suire 2005 Curr Biol 15:566 and Voigt 2006 J Biol "
        "Chem 281:9977 (purified proteins and transfected cells, as "
        "recalled, not re-read here) the p84 or p87 dimer with "
        "p110-gamma responds to G-beta-gamma. No affinity is taken "
        "from them. Assumed 1:1 with free beta-gamma, 1/(U T) "
        "capture and 2 T residence from the borrowed contact class. "
        "The one stock is the obligate dimer: free p110-gamma and "
        "free p87 are not resolved, and the p101 dimer is left out."
    )


class GammaLipidKinase(Component):
    source = (
        "Kurig 2009 Proc Natl Acad Sci 106:20312 (as recalled) RAS "
        "is indispensable for activation of the p87 dimer, unlike "
        "the p101 dimer. Assumed: rapid RAS-GTP contact with a 1 U "
        "half-response, HRAS standing for the RAS family, and no "
        "RAS held. Borrowed class IA conversion scale 1/(U U T) "
        "from l06_tek. One ATP per PIP3, ADP returned, water and "
        "protons buffered."
    )
    docked: Stock = reads_amount(U)
    ras: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    conversion = parameter(1 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    signal = cycle(rate=conversion * docked * ras / (half + ras) * lipid * atp,
                   per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


# Owned here: the cytosolic and the beta-gamma-docked dimer. Free
# beta-gamma, HRAS-GTP, the lipids and ATP keep their owners and
# policies (the l12_adrb2 share on beta-gamma).
free = cell.stock(cytosol, "cytosolic_p87_p110_gamma", U)
docked = cell.stock(cytosol, "g_beta_gamma_p87_p110_gamma", U)
parts: tuple[Component, ...] = (
    BetaGammaDock(receptor=free, sites=partner, occupied=docked).named("l06_pik3r6_beta_gamma_dock"),
    GammaLipidKinase(docked=docked, ras=ras_gtp, lipid=pip2, product=pip3,
                     atp=atp_c, adp=adp_c).named("l06_pik3r6_pip3_synthesis"),
    Access(pool=free).named("l06_pik3r6_free_dimer_access"),
    synthesis(free, 0 * U / T, source="Optional p87-p110-gamma dimer supply. No Translation makes it yet."),
    degradation(free, 0.1 / T, source="Assume 10 T free dimer lifetime. Docked dimer protected."),
)
start: dict[Stock, Quantity] = {free: 0 * U, docked: 0 * U}
