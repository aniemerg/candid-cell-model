"""OPR-Q8TCY5-P32245. MRAP holds surface MC4R in a form that does not
respond to agonist.

PMID 19329486 (Chan et al. 2009, PNAS; human cell lines, surface
expression and cAMP assays): MRAP and its homologue MRAP2 interact
with all five melanocortin receptors; the interaction gives MC2R its
surface expression and signalling, but reduces the responsiveness of
MC1R, MC3R, MC4R and MC5R to the agonist [Nle4,D-Phe7]alpha-MSH.
That is the step behind the negative edge, and it is a change in
responsiveness rather than in surface delivery for MC4R.

Coded here: one MRAP takes one surface MC4R of l01_mc4r into a
complex that binds no alpha-MSH and couples to no Gs, and the
complex comes apart again. Reduced responsiveness is therefore
written as fewer responsive receptors rather than as a weaker
response per receptor, which is the limiting case: the paper reports
lower agonist response without separating affinity from efficacy.

What changes downstream: MC4R exchange in l01_mc4r loads the shared
Gs heterotrimer of l10_vipr1 and so the adenylate cyclase signal, and
it draws on the shared alpha-MSH cohort of l08_asip. With MRAP
present, fewer receptors take peptide, less Gs is loaded and more
alpha-MSH is left for MC1R and the other melanocortin receptors in
this cell. The surface MC4R pool is also drawn on by the nesfatin
route of l01_nesfatin_mc4r and by AGRP in l11_agrp and carried no
allocation policy; one is added for all of them in its owner's file.

Not coded: the MC2R arm, where MRAP is required for surface
expression and signalling; l06_mc2r_arrb2 builds MC2R without it, and
inserting the requirement would rewrite that route, so it stays
unknown here rather than contradicted. MRAP2 is not given a separate
pool, since the paper reports the same direction for both and this
cell has neither; the single pool here stands for the accessory
protein. Assumed: one MRAP per receptor, 1/(U T) encounter and 2 T
residence, and complete loss of response while held. MRAP is absent
by default.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_mc4r import surface
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AccessoryHold(SkaPairing):
    source = (
        "PMID 19329486 interaction with all five melanocortin receptors "
        "and reduced agonist response at MC4R. Assume one MRAP per "
        "receptor with the l01_ska2 values of 1/(U T) encounter and 2 T "
        "residence. No affinity reported."
    )


mrap = cell.stock(cytosol, "surface_mrap", U)
held = cell.stock(cytosol, "mrap_mc4r", U)
parts: tuple[Component, ...] = (
    Access(pool=mrap).named("l02_surface_mrap_access"),
    Access(pool=held).named("l02_mrap_mc4r_access"),
    AccessoryHold(first=surface, second=mrap, pair=held).named("l02_mrap_mc4r_hold"),
    synthesis(mrap, 0 * U / T, source="Conditional surface MRAP cohort. Assumed."),
    degradation(mrap, 0.05 / T, source="Assume a 20 T surface lifetime. Not measured."),
)
# Held counts one MC4R and one MRAP. Vary MRAP at matched receptor and
# alpha-MSH and compare the cyclase signal with MC1R occupancy.
start: dict[Stock, Quantity] = {mrap: 0 * U, held: 0 * U}
