"""Recover choline from a cytosolic glycerophosphocholine pulse.

Follow the choline moiety through GPC, free choline and phosphocholine.
Glycerol 3-phosphate retains the original phosphate. CHKA transfers a new
one from shared ATP. Stop before phosphatidylcholine synthesis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l06_chkb import choline, phosphocholine
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_pnpla6 import gpc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CholineRecovery(Component):
    source = (
        "Q9NPB8 701195 RHEA:16061, GO:0005737. PMID 39510189 supports "
        "GPC conversion to choline in intestinal cells. Consider only "
        "intracellular GPC hydrolysis, with buffered water and no uptake. "
        "UniProt CHKA_HUMAN EC 2.7.1.32 motivates downstream phosphorylation "
        "by active choline kinase alpha. Assume saturating Mg and buffered "
        "protons. Both steps have illustrative 1 T times at unit inputs."
    )
    hydrolase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    choline: Stock = reads_amount(U)
    glycerol: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    recover = cycle(
        rate=cleavage * hydrolase * substrate,
        per_cycle=[spend(1, substrate), form(1, choline), form(1, glycerol)], publish_extent=True,
    )
    phosphorylate = cycle(
        rate=turnover * kinase * choline * atp,
        per_cycle=[move(1, choline, product), move(1, atp, adp)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_gpcpd1", U)
chka = cell.stock(cytosol, "active_chka", U)
glycerol3p = cell.stock(cytosol, "glycerol_3_phosphate", U)
# l03_slc25a48 shares free choline across mitochondrial import and both kinases.
route = CholineRecovery(
    hydrolase=active, kinase=chka, substrate=gpc, choline=choline, glycerol=glycerol3p,
    product=phosphocholine, atp=atp_c, adp=adp_c,
)
# Newly supplied GPCPD1 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_gpcpd1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as gpcpd1_location
from runs.nuclear_inventory import cell as gpcpd1_inventory
from runs.contributions.l09_turnover import Access as gpcpd1_access
gpcpd1_unloaded = gpcpd1_inventory.stock(gpcpd1_location, "gpcpd1_unloaded", U)
gpcpd1_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    route,
    synthesis(gpcpd1_unloaded, 0.05 * U / T, source="Assume unit steady GPCPD1 abundance."),
    degradation(gpcpd1_unloaded, gpcpd1_retirement, source="Illustrative 20 T mean lifetime."),
    synthesis(chka, 0.05 * U / T, source="Assume unit steady CHKA site abundance."),
    degradation(chka, 0.05 / T, source="Use the same synthetic lifetime as GPCPD1."),
    # Owner policy for free CHKA, which l05_plin2_chka marks for the droplet beside its loss.
    Access(pool=chka).named("active_chka_access"),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, chka: 1 * U, glycerol3p: 0 * U,
}
start[gpcpd1_unloaded] = 0 * U
parts = (*parts,
    gpcpd1_access(pool=gpcpd1_unloaded).named("bl_gpcpd1_unloaded_access"),
    gpcpd1_access(pool=active).named("bl_gpcpd1_competent_access"),
)
