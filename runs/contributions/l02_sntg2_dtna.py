"""UPB-Q9NY99-Q9Y4J8. Gamma2-syntrophin can take the dystrobrevin
syntrophin site, so alpha1-syntrophin does not.

PMID 10747910 (Piluso et al. 2000, J Biol Chem; yeast two-hybrid and
pull-down, with antibody and in situ work in rat and human neurons):
gamma1- and gamma2-syntrophin are new members of the syntrophin
family that bind the C-terminal region of dystrophin and related
proteins. Gamma2 transcript is highest in brain and present at lower
level in other tissues. The dystrobrevin of this pair is covered by
the paper's "related proteins" rather than named, which is the weakest
part of this item and is said so here.

Coded here: one free gamma2-syntrophin occupies the vacant syntrophin
site on the DTNA-bearing laminin-211 dystroglycan complex of
l02_dgc_dtna, the same site alpha1-syntrophin fills there and that
l01_dmd_snta1 also draws on. So gamma2 supply lowers the SNTA1-filled
complex and leaves more free SNTA1 for the direct dystrophin site,
while an occupied complex is withheld from nidogen attachment and
dystrophin exchange exactly as its owner describes. That complex pool
had two spenders and no allocation policy; one is added with its
owner.

Assumed: one gamma2 per site, with the 1/(U T) association and 0.1/T
release l02_dgc_dtna borrows from the dystrophin model, so the two
syntrophins are given equal affinity, which was not measured. The
single-site DTNA splice form is the one its owner selected, so one
syntrophin excludes the other here. The dystrophin C-terminal site
itself is left to SNTA1 in l01_dmd_snta1 rather than contested, since
no site count is established for gamma2. Gamma2 is largely neuronal
while this complex is a muscle pulse; both are conditional and absent
by default, so the combination is a comparison, not a claim about one
cell type.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_dmd_snta1 import SyntrophinSite
from runs.contributions.l02_dgc_dtna import scaffold
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GammaSyntrophinSite(SyntrophinSite):
    source = (
        "PMID 10747910 binding of the dystrophin C-terminal region by "
        "gamma2-syntrophin. Assume one per DTNA site and keep the "
        "l02_dgc_dtna 1/(U T) association and 0.1/T release, giving "
        "the two syntrophins equal affinity. Not measured."
    )


sntg2 = cell.stock(cytosol, "available_sntg2", U)
filled = cell.stock(cytosol, "dgc_lm211_dtna_sntg2", U)
parts: tuple[Component, ...] = (
    Access(pool=sntg2).named("l02_sntg2_access"),
    Access(pool=filled).named("l02_dtna_sntg2_access"),
    GammaSyntrophinSite(available=scaffold, partner=sntg2,
                        filled=filled).named("l02_sntg2_dtna_site"),
    synthesis(sntg2, 0 * U / T, source="Conditional gamma2-syntrophin supply. Assumed."),
    degradation(sntg2, 0.05 / T, source="Assume a 20 T free lifetime, as for free SRCIN1."),
)
# Filled counts one DAG1 pair, laminin, dystrophin, DTNA and one
# gamma2. Vary gamma2 at matched SNTA1 and compare the two filled forms.
start: dict[Stock, Quantity] = {sntg2: 0 * U, filled: 0 * U}
