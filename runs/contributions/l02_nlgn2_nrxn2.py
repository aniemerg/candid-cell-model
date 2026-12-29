"""OPR-Q8NFZ4-Q9P2S2. Surface NRXN2-beta can take an apposed NLGN2
site, so the two neuroligins and the two neurexins compete.

PMID 8576240 (Ichtchenko et al. 1996, J Biol Chem) is the step behind
the signed edge: it reports the structures, alternative splicing and
neurexin binding of multiple neuroligins, establishing that
neuroligins other than NLGN1, NLGN2 among them, bind beta-neurexins.
The other records are interaction and ligand-receptor database
entries, which give no step, context or rate; adult behaviour, the
context the entry offers, is not supported by anything here and is
not modelled.

Coded here: the surface NRXN2-beta that l02_nrxn2 delivers can occupy
an opposing NLGN2 site of l02_mdga1, using that module's own contact
class and rates, beside the apposed NLGN1 sites it already binds. So
NRXN2 supply lowers the NLGN2 sites left for NRXN1-beta and its CASK
and phospho-NLGN2 states, MDGA1 masking in cis removes sites from
both neurexins at once, and NLGN2 sites in turn lower the surface
NRXN2 left for the NLGN1 contact that retains PSD-95 in
l01_nlgn1_dlg4. The surface NRXN2 pool had one exit and now has two,
so a policy is added with its owner.

Assumed: one NRXN2-beta per site and equal affinity with NRXN1-beta,
since the paper compares binding qualitatively and this cell declines
to borrow the measured NRXN1-beta affinity, as l02_nrxn2 says. Both
neurexin and neuroligin cohorts are opposing-boundary inputs with no
dynamics for the second cell, and no functional synapse is inferred.
NRXN2 cargo is absent by default.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_mdga1 import NeuroliginTwoContact, sites
from runs.contributions.l02_nrxn2 import surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeurexinTwoContact(NeuroliginTwoContact):
    source = (
        "PMID 8576240 beta-neurexin binding by neuroligins other than "
        "NLGN1. One NRXN2-beta per unmasked NLGN2 site, with the "
        "l02_mdga1 contact rates and equal affinity to NRXN1-beta "
        "assumed. No affinity is borrowed."
    )


occupied = cell.stock(cytosol, "nrxn2_beta_nlgn2_trans", U)
parts: tuple[Component, ...] = (
    Access(pool=occupied).named("l02_nrxn2_nlgn2_contact_access"),
    NeurexinTwoContact(receptor=surface, sites=sites,
                       occupied=occupied).named("l02_nlgn2_nrxn2_contact"),
)
# The trans state counts one NLGN2 site and one surface NRXN2-beta.
# Vary NRXN2 delivery at matched NRXN1-beta and MDGA1 and compare the
# two trans states and the PSD-95 retained on the NLGN1 contact.
start: dict[Stock, Quantity] = {occupied: 0 * U}
