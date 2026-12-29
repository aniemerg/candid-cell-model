"""O75420 GIGYF1. A transient GYF partner of receptor-bound GRB10 on IGF1R.

PMID 12771153 (Giovannone et al. 2003, J Biol Chem; yeast two-hybrid
and IGF-I receptor-expressing R+ fibroblasts): a GYF-homologous
sequence of GIGYF1 binds the tandem proline-rich regions in the GRB10
N terminus, while GRB10 links to IGF-I and insulin receptors through
its C-terminal domains. IGF-I stimulation increases GIGYF1 binding to
GRB10. GRB10 and GIGYF1 transiently bind the receptor, then GIGYF1
dissociates while GRB10 stays. Overexpressing the GRB10-binding
fragment of GIGYF1 raises IGF-I-stimulated receptor tyrosine
phosphorylation.

Two steps, both on stocks that exist. Free GRB10 (l05_grb10, the pool
that LRP6 and the l06_grb10_insr mask also draw) takes one active
IGF1-IGF1R (l06_igf1r) into a masked state. Free GIGYF1 then joins the
receptor-bound GRB10 and leaves again. Binding only to receptor-bound
GRB10 is how the stimulus dependence is written. Basal pairing in the
cytosol is real in the two-hybrid and is left out as unquantified.

What a second step sees: masked IGF1R is not available to IRS2 docking
(l06_igf1r_irs2) or to the receptor's own substrate step, by analogy
with GRB10 blocking IRS access on the insulin receptor (PMID 12493740).
While GIGYF1 is on, GRB10 cannot leave, so GIGYF1 lengthens the mask
and holds GRB10 away from INSR and LRP6. That direction is an
assumption. The fragment result shows only that the GYF contact
modulates receptor phosphorylation, and UniProt says GIGYF1 may act
cooperatively with GRB10. Set the join rate to zero to remove it.

Off without GRB10 and GIGYF1, which both start at zero. Compare
IRS2 release, INSR masking and Axin capture across GIGYF1 at matched
IGF1 and GRB10. Each state counts once toward receptor, IGF1, receptor
phosphate, GRB10 and GIGYF1. The 4EHP and DDX6 translational repression
role of GIGYF proteins (PMID 31439631) is not modeled here.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_grb10 import free as grb10
from runs.contributions.l06_igf1r import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Grb10IgfMask(TransContact):
    source = (
        "PMID 12771153, GRB10 on the IGF-I receptor through its "
        "C-terminal domains. No rate measured. Borrow the 1/(U T) "
        "capture of the GRB14 and GRB10 masks on INSR and the 2 T "
        "residence of this contact class. Exclusion of IRS2 is carried "
        "over from the insulin receptor (PMID 12493740), not shown here."
    )


class GyfTransientJoin(TransContact):
    source = (
        "PMID 12771153, stimulus-increased and transient GIGYF1 binding "
        "with GRB10 remaining on the receptor. Assumed 1:1 at 1/(U T) "
        "with a 2 T stay. GRB10 release is blocked while GIGYF1 is "
        "bound, an assumed cooperative reading."
    )


gigyf, masked, ternary = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_gigyf1", "grb10_active_igf1_igf1r", "gigyf1_grb10_active_igf1_igf1r",
))
parts: tuple[Component, ...] = (
    Grb10IgfMask(receptor=active, sites=grb10, occupied=masked).named("l06_grb10_igf1r_mask"),
    GyfTransientJoin(receptor=masked, sites=gigyf, occupied=ternary).named("l06_gigyf1_grb10_join"),
    Access(pool=masked).named("l06_grb10_igf1r_access"),
    Access(pool=gigyf).named("l06_available_gigyf1_access"),
    synthesis(gigyf, 0 * U / T, source="Optional GIGYF1 supply. No Translation makes it."),
    degradation(gigyf, 0.05 / T, source="Assumed 20 T free adaptor lifetime. Receptor-bound form protected."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
