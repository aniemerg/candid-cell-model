"""P51805 PLXNA3. A third plexin that takes either neuropilin context.

UniProt P51805: coreceptor for SEMA3A and SEMA3F. PMID 19909241
(Zachary 2009, review) places plexins with neuropilins in class 3
semaphorin receptor complexes. The cell had PLXNA1 with NRP1 or NRP2
(l01_sema3a, l06_sema3b) and PLXNA2 with NRP1 (l05_plxna2). Add PLXNA3
with both contexts and with SEMA3F, which the cell lacked.

One surface PLXNA3 commits with one NRP1 and one SEMA3A, or with one
NRP2 and one SEMA3F, borrowing the l05_plxna2 capture (mouse
Sema3A-PlxnA2-Nrp1 structure, PMID 23104057, assumed conserved). Two
liganded units of one kind pair into a dimer that resets membrane
RAP1B-GTP, as in l01_plexin_rap (PMID 22253263, purified plexin
intracellular regions, dimer-activated Rap GAP). That activity is
borrowed across the family. It is not shown for PLXNA3 in the sources
read here.

Recruited partners and what they withhold: SEMA3A and NRP1 taken here
are unavailable to PLXNA1 priming of CRMP2, to PLXNA2 and to FARP2.
NRP2 taken here is unavailable to the SEMA3B route. Active RAP1B reset
here is lost to talin recruitment. Neuronal context, off without
surface PLXNA3. Compare CRMP2 priming and RAP1B-talin at matched SEMA3A
with PLXNA3 varied, with and without SEMA3F. Mixed dimers across the two
contexts are not resolved.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_sema3a import ligand as sema3a, nrp1
from runs.contributions.l05_plxna2 import PlexinRapGap, PlexinTwoAssembly, active, idle, phosphate_c
from runs.contributions.l06_sema3b import nrp2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PlexinThreeAssembly(PlexinTwoAssembly):
    source = (
        "UniProt P51805 for the two ligand contexts. No affinity is "
        "taken. Borrow committed capture at 1/(U U T) from l05_plxna2 "
        "for both, so the contexts differ by neuropilin and ligand "
        "supply alone. Which context PLXNA3 prefers is left open."
    )


class PlexinThreeRapGap(PlexinRapGap):
    source = (
        "PMID 22253263 dimer-activated Rap GAP, borrowed across plexin "
        "family members with the l01_plexin_rap pairing, 2 T residence "
        "and 1/T hydrolysis at unit dimer. One GDP retained and one Pi "
        "released per RAP1B."
    )


receptor = cell.stock(cytosol, "surface_plxna3", U)
sema3f = cell.stock(cytosol, "sema3f_outside", U)
parts: tuple[Component, ...] = (
    Access(pool=receptor).named("l06_surface_plxna3_access"),
    synthesis(receptor, 0 * U / T, source="Optional neuronal surface PLXNA3 pulse."),
    degradation(receptor, 0.05 / T, source="Assumed 20 T free surface lifetime. Liganded units protected over the pulse."),
)
start: dict[Stock, Quantity] = {receptor: 0 * U, sema3f: 0 * U}
for label, nrp, ligand in (("nrp1", nrp1, sema3a), ("nrp2", nrp2, sema3f)):
    site = cell.stock(cytosol, "liganded_" + label + "_plxna3", U)
    dimer = cell.stock(cytosol, "liganded_" + label + "_plxna3_dimer", U)
    parts += (
        PlexinThreeAssembly(receptor=receptor, site=site, dimer=dimer, nrp=nrp,
                            ligand=ligand).named("l06_plxna3_" + label + "_assembly"),
        PlexinThreeRapGap(site=site, enzyme=dimer, loaded=active, spent=idle,
                          pi=phosphate_c).named("l06_plxna3_" + label + "_rap_reset"),
    )
    start.update({site: 0 * U, dimer: 0 * U})
