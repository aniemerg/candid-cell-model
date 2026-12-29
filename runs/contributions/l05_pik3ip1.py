"""Q96FE7 PIK3IP1. A membrane protein that holds class IA PI3K inactive.

Zhu et al. 2007 (PMID 17475214, Biochem Biophys Res Commun 358:66;
the GO IDA source; transfected cells and in vitro kinase assay):
PIK3IP1 has a domain resembling the p85 regulatory subunit, binds
the p110 catalytic subunit, and lowers PI3K activity and downstream
signaling. The contact (coprecipitation) and the fall in activity
(lipid kinase assay) are both measured there. He et al. 2008 (Cancer
Res 68:5591, mouse liver) support the same direction in hepatocytes.

Client: the preformed class IA PI3K equivalent of l12_pdgfra, the
one pool that PDGFRA, ERBB3, TIE2, IRS2 and the other phosphotyrosine
docking sites draw on. Surface PIK3IP1 takes one PI3K per copy into a
held pair. Availability to another component: a held PI3K cannot dock
on any marked receptor tail, and no lipid conversion is attached to
the pair, so PIP3 formed per receptor pulse falls with PIK3IP1. The
pair releases both partners intact. PI3K lifetime is not changed.

Full inhibition while held is a limiting case of the measured
reduction. The stoichiometry is assumed. The IBA endopeptidase term
comes from the kringle domain family. No protease activity of
PIK3IP1 is reported in the sources used here and none is modeled.

PIK3IP1 starts absent with zero supply, so the default cell is
unchanged. Compare docked PI3K and PIP3 at equal receptor pulse
across PIK3IP1. Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_pdgfra import EffectorBinding, free as pi3k
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InhibitoryHold(EffectorBinding):
    source = (
        "Q96FE7, PMID 17475214. No affinity is reported. Borrowed: "
        "the l12_pdgfra docking scale, 1/(U T) capture and 2 T "
        "residence, so PIK3IP1 competes with a marked tail on equal "
        "terms per copy. One PI3K per PIK3IP1 is assumed."
    )


inhibitor, held = states = tuple(
    cell.stock(cytosol, name, U) for name in ("surface_pik3ip1", "pik3ip1_class_ia_pi3k")
)
parts: tuple[Component, ...] = (
    InhibitoryHold(site=inhibitor, free=pi3k, bound=held).named("l05b_pik3ip1_pi3k_hold"),
    Access(pool=inhibitor).named("l05b_pik3ip1_access"),
    synthesis(inhibitor, 0 * U / T, source="Optional PIK3IP1 supply. No Translation makes it."),
    degradation(inhibitor, 0.05 / T, source="Assume 20 T lifetime of unoccupied PIK3IP1."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
