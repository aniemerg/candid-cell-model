"""Q8WYR1 PIK3R5 (p101). The more beta-gamma-sensitive PI3K gamma dimer.

l06_pik3r6 added the p87 (p84) dimer of p110-gamma and left the p101
dimer out. Add it as a second class IB kinase on the same free
G-beta-gamma (l11_gnao1 partner), the same PI(4,5)P2 (l05_bdkrb2) and
the same PIP3 pool (l06_tek).

PMID 10358071 (Krugmann et al. 1999, J Biol Chem; truncation panels in
vitro and in cells, enzyme first purified from pig neutrophils, human
p101 cloned): large parts of p101 bind the N-terminal half of
p110-gamma, and the p101 N-terminal region is indispensable for
activation of the heterodimer by G-beta-gamma. PMID 15797027 (Suire et
al. 2005, Curr Biol; recombinant and endogenous proteins): the
p84:p110-gamma heterodimer is approximately 4-fold less sensitive to
G-beta-gamma than p101:p110-gamma.

A docked unit holds one p101:p110-gamma dimer and one beta-gamma, both
returned on release, and that beta-gamma cannot rejoin G-alpha or serve
the p87 dimer meanwhile. The docked kinase turns PI(4,5)P2 into PIP3
with one ATP each and is retained. Unlike the p87 dimer in l06_pik3r6 it
is not gated on RAS-GTP here. Compare PIP3 made and beta-gamma left for
heterotrimer reassembly at matched free beta-gamma with the p101 or the
p87 dimer supplied. Myeloid context, off without a dimer input.

p110-gamma is counted inside each dimer. Neither module resolves a free
catalytic pool, so the two regulators compete for beta-gamma and lipid,
not for p110-gamma.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_tek import adp_c, atp_c, pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class P101BetaGammaDock(TransContact):
    source = (
        "PMID 10358071 for the p101 requirement and PMID 15797027 for "
        "the ratio. Measured in vitro and borrowed: about 4-fold higher "
        "beta-gamma sensitivity than the p84 dimer. Applied as 4/(U T) "
        "capture against the 1/(U T) of l06_pik3r6, with the same 2 T "
        "residence, so the midpoint is 4-fold lower. Placing the whole "
        "ratio on capture is an assumption. 1:1 with free beta-gamma."
    )


class P101LipidKinase(Component):
    source = (
        "Borrow the class IA conversion scale 1/(U U T) that l06_tek and "
        "l06_pik3r6 use. One ATP per PIP3, ADP returned, water and "
        "protons buffered. No RAS term: the sibling module records RAS "
        "as required for the p87 dimer and not for the p101 dimer "
        "(Kurig 2009, Proc Natl Acad Sci 106:20312, as recalled there). "
        "Any additional RAS stimulation of p110-gamma is left out, not "
        "set to zero."
    )
    docked: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    conversion = parameter(1 / (U * U * T), nonnegative=True)
    signal = cycle(rate=conversion * docked * lipid * atp,
                   per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


# Owned here: the cytosolic and the beta-gamma-docked p101 dimer. Free
# beta-gamma, the lipids and ATP keep their owners and policies.
free = cell.stock(cytosol, "cytosolic_p101_p110_gamma", U)
docked = cell.stock(cytosol, "g_beta_gamma_p101_p110_gamma", U)
parts: tuple[Component, ...] = (
    P101BetaGammaDock(receptor=free, sites=partner, occupied=docked,
                      association=4 / (U * T)).named("l06_pik3r5_beta_gamma_dock"),
    P101LipidKinase(docked=docked, lipid=pip2, product=pip3, atp=atp_c,
                    adp=adp_c).named("l06_pik3r5_pip3_synthesis"),
    Access(pool=free).named("l06_pik3r5_free_dimer_access"),
    synthesis(free, 0 * U / T, source="Optional p101-p110-gamma dimer supply. No Translation makes it yet."),
    degradation(free, 0.1 / T, source="Assume 10 T free dimer lifetime as for the p87 dimer. Docked dimer protected."),
)
start: dict[Stock, Quantity] = {free: 0 * U, docked: 0 * U}
