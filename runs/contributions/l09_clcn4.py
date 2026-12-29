"""P51793. PMID 28972156 human ClC-4 localization in expression
systems and cultured astrocytes. Choose ClC-3a for late endosomes
and ClC-3c for recycling endosomes. Track one ClC-4 transport site
per heterodimer. ClC-3 partner currents unresolved. Compare NHE6
activity and downstream lysosomal chloride delivery. Count chloride
in both lumen pools and cytosol, and return one H+ per two Cl-.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_clcn5 import chloride, protons, chloride_in, h_in
from runs.contributions.l09_clcn7 import ChlorideAccumulation
from runs.contributions.l09_spop import Assembly
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_clcn6 import acid, loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndosomeTargeting(Assembly):
    source = (
        "One ClC-4 plus one splice partner. Assume 1 T assembly "
        "and delivery at unit partner, leaving unmatched ClC-4 in ER."
    )


class ClcFourExchange(ChlorideAccumulation):
    source = (
        "P51793, PMID 18063579. Select coupled exchange only. Borrow "
        "ClC-5 and ClC-6 0.25/(U T) loading rate with two 1 U chloride "
        "occupancies. Hold voltage permissive during the acid pulse. "
        "No inference of current magnitude or reversal potential."
    )


four, a, c, late, recycling = (
    cell.stock(cytosol, name, U) for name in (
        "er_clcn4", "er_clcn3a", "er_clcn3c", "late_clcn3a_clcn4", "recycling_clcn3c_clcn4",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=four).named("clcn4_partner_access"),
    Access(pool=acid).named("late_proton_access"),
    synthesis(four, 0 * U / T, source="Optional ER ClC-4 cohort."),
    *(component for partner, carrier, lumen, proton, label in (
        (a, late, loaded, acid, "late"), (c, recycling, chloride, protons, "recycling"),
    ) for component in (
        EndosomeTargeting(core=four, adaptor=partner, active=carrier).named("target_clcn4_" + label),
        ClcFourExchange(carrier=carrier, cyt=chloride_in, lumen=lumen, proton=proton,
                        returned=h_in).named("clcn4_" + label),
        degradation(carrier, 0.1 / T, source="Borrow endosomal ClC-6 lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (four, a, c, late, recycling)}
