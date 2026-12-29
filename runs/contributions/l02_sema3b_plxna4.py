"""OPR-Q13214-Q9HCM2. SEMA3B signals through plexin-A4 as well as
plexin-A1, so the two plexins compete for the liganded neuropilin.

PMID 25335892 (Sabag et al. 2014, J Cell Sci; human endothelial and
glioblastoma cells, silencing and rescue) resolves the step: class 3
semaphorins bind neuropilins, which associate with class A plexins to
transduce the signal, and Sema3B signalling required plexin-A4 and
one of the two neuropilins, while Sema3A depended on neuropilin-1,
plexin-A1 and plexin-A4. Silencing plexin-A2 abolished Sema3B
signalling, and overexpressing it rescued plexin-A1- or
plexin-A4-silenced cells.

l06_sema3b builds one SEMA3B site from ligand, NRP2 and surface
plexin-A1 and uses it to recruit MICAL1, which oxidizes actin. Coded
here is the second arm the record requires: the same ligand and NRP2
with the surface plexin-A4 of l05_plxna4 instead, forming a parallel
site that recruits MICAL1 and oxidizes actin by the same component
and rates. So SEMA3B signalling no longer needs plexin-A1 alone, and
the two plexins compete for ligand and NRP2.

What changes downstream of plexin-A4: the surface pool is shared with
the SEMA3A arm through NRP1 and the direct SEMA6A contact in
l05_plxna4, both of which form liganded dimers there, so plexin-A4
spent on SEMA3B is withdrawn from those; its pool already carries one
policy with its owner. Downstream of the new site, MICAL1 and the
oxidized actin it makes are the shared pools of l06_sema3b.

Not coded: plexin-A2, which the record makes necessary for Sema3B and
which can substitute for either of the others. This cell has no
plexin-A2 stock, and adding one would mean inventing its two
substitution routes, so it is unknown here, not zero; the plexin-A4
arm therefore stands on its own rather than requiring A2 beside it.
Assumed: the l06_sema3b association, recruitment and release rates
unchanged and equal for the two plexins, which the silencing
experiments do not separate. Nothing happens without the SEMA3B,
NRP2 and plexin-A4 cohorts, all conditional.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_plxna4 import receptor
from runs.contributions.l06_sema3b import SemaphorinRecruitment, free, ligand, nrp2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlexinFourSite(SemaphorinRecruitment):
    source = (
        "PMID 25335892 plexin-A4 requirement for Sema3B signalling. "
        "Keep the l06_sema3b assumptions and rates: one ligand and one "
        "of each coreceptor per site, 1 T recruitment at unit inputs "
        "and reversible MICAL1 occupancy. Equal rates for the two "
        "plexins are assumed; the silencing does not separate them."
    )


site = cell.stock(cytosol, "liganded_nrp2_plxna4", U)
active = cell.stock(cytosol, "plxna4_active_mical1", U)
parts: tuple[Component, ...] = (
    Access(pool=site).named("l02_nrp2_plxna4_site_access"),
    PlexinFourSite(ligand=ligand, nrp2=nrp2, plexin=receptor, site=site, free=free,
                   active=active).named("l02_sema3b_plxna4_site"),
)
# The site counts one SEMA3B, one NRP2 and one plexin-A4; the active
# state also one MICAL1. Vary plexin-A4 at matched plexin-A1 and
# compare oxidized actin with the SEMA3A and SEMA6A dimers.
start: dict[Stock, Quantity] = {site: 0 * U, active: 0 * U}
