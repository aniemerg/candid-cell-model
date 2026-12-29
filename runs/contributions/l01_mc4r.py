"""Finite alpha-MSH capture by surface melanocortin-4 receptor.

P32245 and PMC8563965 support alpha-MSH recognition by human MC4R
coupled to Gs. Use a short surface comparison with permissive external
calcium, distinct from a ciliary domain. Omit basal activity. Use
the shared extracellular peptide cohort, with MC1R replaced by MC4R
for an isolated neuronal comparison. Simultaneous presence is an
allocation scenario and does not imply endogenous coexpression.

Compare cyclase signal at equal receptor amount. Count peptide in
free, MC1R-bound and MC4R-bound forms. Gs follows the shared reset.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l10_vipr1 as vip
from runs.contributions.l06_pac1 import PeptideAccess
from runs.contributions.l08_asip import msh
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MC4Exchange(vip.PeptideExchange):
    source = (
        "PMC8563965. Resolve one peptide per receptor. Borrow VPAC1 "
        "1 T unit-input encounter, 1 T residence and effective exchange "
        "rate for illustration. Share ligand at two uses per T."
    )


surface = cell.stock(cytosol, "surface_mc4r", U)
bound = cell.stock(cytosol, "mc4r_msh", U)
parts: tuple[Component, ...] = (
    PeptideAccess(available=msh).named("alpha_msh_access"),
    # l02_mrap_mc4r holds the same surface receptor, a second consumer.
    Access(pool=surface).named("surface_mc4r_access"),
    MC4Exchange(ligand=msh, receptor=surface, bound=bound, assembled=vip.trimer,
                alpha=vip.active, beta_gamma=vip.partner, donor=vip.gtp, released=vip.gdp),
)
start: dict[Stock, Quantity] = {surface: 0 * U, bound: 0 * U}
