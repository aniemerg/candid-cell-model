"""R-HSA-216048. PMID 16413178 recombinant integrin panel
supports preferential alpha6beta4 and alpha3beta1 binding to
332 and 511/521. Select alpha6beta4 on basal epithelium. Its
332 contact already feeds plectin. Do not assign weaker 211/221
contacts. For alpha3beta1 the current talin-beta1 proxy already
binds 332 and 511/521 in l05_alpha6_laminin. Avoid a second
reaction on identical substrates or treating that as a distinct
alpha3 cohort.

Compare hemidesmosomal plectin retention and BCAM access with
an extra nidogen-bound alpha5 laminin pulse. One receptor, one
trimer and one nidogen per contact. The alpha5 contacts model
early competition only. Their plectin recruitment is unresolved.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_hemidesmosome import receptor
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l05_alpha6_laminin import ln511, ln521
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BasalAlphaFive(MatrixContact):
    source = "Borrow effective alpha6beta1 encounter of 1/(U T) and 2 T residence. Beta4 carries no talin here."


one = cell.stock(cytosol, "basal_alpha6_beta4_nidogen_ln511", U)
two = cell.stock(cytosol, "basal_alpha6_beta4_nidogen_ln521", U)
parts: tuple[Component, ...] = (
    Access(pool=receptor).named("basal_alpha6_beta4_access"),
    BasalAlphaFive(receptor=receptor, matrix=ln511, bound=one).named("alpha6beta4_ln511"),
    BasalAlphaFive(receptor=receptor, matrix=ln521, bound=two).named("alpha6beta4_ln521"),
)
start: dict[Stock, Quantity] = {one: 0 * U, two: 0 * U}
