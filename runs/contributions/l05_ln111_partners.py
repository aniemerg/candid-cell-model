"""R-HSA-216051. Colognato et al. 1997 supports alpha1beta1
and alpha2beta1 binding at the laminin alpha-chain N-terminus.
Transfer the mouse LAMA1 contact to human 111 and select alpha7X2
for the separate muscle cohort (PMID 16413178). l12_laminin111
already provides alpha6beta1 capture. Restrict alpha7 to accessible
unmodified receptors in l11_art1, with talin status unresolved.

Assume one contact per nidogen-retained trimer, a crowded-surface
limit despite distinct contact regions. At fixed matrix input vary
each integrin separately. Follow collagen access and the residual
substrate for ART1. Each adhesion holds one trimer and one nidogen,
one beta1 receptor and, in the alpha1 and alpha2 arms, one talin.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact, alpha1, alpha2
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_art1 import receptor
from runs.contributions.l12_laminin111 import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LnOneContact(MatrixContact):
    source = "Borrow alpha6beta1 unit capture and 2 T residence for comparison. Buffer divalent ions."


one, two, seven = states = tuple(
    cell.stock(cytosol, "matrix_cpx1265_" + name, U)
    for name in ("alpha1beta1_talin", "alpha2beta1_talin", "alpha7beta1")
)
parts: tuple[Component, ...] = (
    Access(pool=receptor).named("unmodified_alpha7beta1_access"),
    LnOneContact(receptor=alpha1, matrix=site, bound=one).named("alpha1_ln111"),
    LnOneContact(receptor=alpha2, matrix=site, bound=two).named("alpha2_ln111"),
    LnOneContact(receptor=receptor, matrix=site, bound=seven).named("alpha7_ln111"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
