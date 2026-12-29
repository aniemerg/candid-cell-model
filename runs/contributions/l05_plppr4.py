"""Q7Z2D5 PLPPR4 (PRG-1). A postsynaptic membrane protein that takes
LPA out of the cleft and so sets how much reaches LPA receptors.

UniProt Q7Z2D5: postsynaptic density membrane protein that
indirectly regulates glutamatergic transmission through LPA
signaling. Trimbuch et al., Cell 2009 (mouse): PRG-1 sits at the
postsynaptic density of glutamatergic synapses, mediates uptake of
labelled LPA into cells, and its loss gives hyperexcitability that
depends on the presynaptic LPA2 receptor. PMID 26671989 (Vogt et
al., EMBO Mol Med 2016; human variant in cells and mouse knock-in):
a PRG-1 variant that cannot internalize LPA loses this control. The
phosphatidate phosphatase annotation of the packet is by family
only: PRG-1 lacks residues needed for catalysis, so no hydrolysis is
modeled and the lipid enters intact.

Partner taken up: external LPA, the oleoyl tracer of l09_lpar6. One
surface PLPPR4 binds one LPA and carries it inward, the protein
returns to the surface, and the lipid joins ER 1-oleoyl LPA of
l03_gpat3. Second signaling step: LPA taken in is unavailable to
LPAR2, LPAR4 and LPAR6 and to outer PLPP2, so Gq loading and PIP2
cleavage by LPAR2 fall as PLPPR4 rises. Second mechanism inside:
the acyltransferases and EPHX2 that use ER oleoyl LPA see more
substrate. With an external LPA pulse and surface LPAR2 supplied,
vary PLPPR4 and compare occupied LPAR2, active Gq and ER oleoyl LPA.
LPA is conserved over outside + receptor-bound + PLPPR4-bound +
inside. PLPPR4 is conserved over free + loaded apart from supply
and loss.

Absorbed or unresolved: whether PRG-1 is itself the carrier or
hands LPA to another route is open; one lumped inward step stands
for passage across the membrane and delivery to the ER, with no
energy cost assigned. The pre- and postsynaptic membranes share the
one external LPA pool. The calmodulin and PP2A contacts of the
intracellular tail and any O-glycan control are not modeled.
Neuronal context, off without the optional PLPPR4 supply. Rates are
assumed model scales. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_gpat3 import lpa as inside
from runs.contributions.l09_lpar6 import lpa as outside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LipidInternalization(Component):
    source = (
        "Trimbuch et al. 2009 and PMID 26671989 for PRG-1 dependent "
        "LPA uptake. No affinity or rate is taken. Assume 1:1 capture "
        "at 1/(U T), 1/T escape back to the cleft and 1/T inward "
        "delivery, so half of the captured lipid enters. The protein "
        "is returned to the surface by either exit."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * carrier * outside,
                 per_cycle=[spend(1, carrier), spend(1, outside), form(1, loaded)])
    back = cycle(rate=escape * loaded,
                 per_cycle=[spend(1, loaded), form(1, carrier), form(1, outside)])
    enter = cycle(rate=delivery * loaded,
                  per_cycle=[spend(1, loaded), form(1, carrier), form(1, inside)],
                  publish_extent=True)


carrier = cell.stock(cytosol, "postsynaptic_plppr4", U)
loaded = cell.stock(cytosol, "plppr4_lpa", U)
parts: tuple[Component, ...] = (
    LipidInternalization(carrier=carrier, outside=outside, loaded=loaded,
                         inside=inside).named("l05_plppr4_lpa_uptake"),
    # Capture and loss draw on free PLPPR4; escape and delivery on the
    # loaded form. External LPA keeps the l11_plpp2 share.
    Access(pool=carrier).named("l05_plppr4_access"),
    Access(pool=loaded).named("l05_plppr4_lpa_access"),
    synthesis(carrier, 0 * U / T, source="Optional neuronal PLPPR4 surface supply. No Translation makes it."),
    degradation(carrier, 0.05 / T, source="Assume 20 T surface lifetime, as for PLPP3. Loaded form protected."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, loaded: 0 * U}
