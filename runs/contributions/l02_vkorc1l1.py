"""RHEA:57744 in the reductive direction. PMID 21367861 reports
both epoxide and quinone reductase activities for human ER VKORC1L1
in HEK293T cells. Select K1 in the common GGCX pools. Keep the
unresolved protein electron donor as a closed ER dithiol pulse.
No specific PDI paralog, donor regeneration or plasma activity assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l11_f7_export import reduced, epoxide
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class VitaminKRecovery(Component):
    source = (
        "Assume competing epoxide and quinone with matched 1 U "
        "midpoints. Borrow GGCX 1/T saturated turnover, with 1 U "
        "dithiol midpoint. Buffer water and protons. One protein "
        "dithiol provides two electrons per reduction."
    )
    enzyme: Stock = reads_amount(U)
    oxide: Stock = reads_amount(U)
    quinone: Stock = reads_amount(U)
    quinol: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _scale = turnover * enzyme * donor / (half + donor) / (half + oxide + quinone)
    recover = cycle(rate=_scale * oxide,
                    per_cycle=[move(1, oxide, quinone), move(1, donor, spent)], publish_extent=True)
    reduce = cycle(rate=_scale * quinone,
                   per_cycle=[move(1, quinone, quinol), move(1, donor, spent)], publish_extent=True)


active, quinone, donor, spent = states = tuple(cell.stock(cytosol, label, U) for label in (
    "er_active_vkorc1l1", "er_phylloquinone", "er_vkor_protein_dithiol", "er_vkor_protein_disulfide",
))
parts: tuple[Component, ...] = (
    VitaminKRecovery(enzyme=active, oxide=epoxide, quinone=quinone, quinol=reduced,
                     donor=donor, spent=spent),
    Access(pool=donor).named("vkorc1l1_thiol_access"),
    synthesis(active, 0 * U / T, source="Optional ER membrane delivery in coexpressing cells."),
    degradation(active, 0.05 / T, source="Borrow ER glycosyltransferase 20 T free lifetime."),
)
# Compare GGCX consumption at matched K1 and varying dithiol.
# Epoxide + quinone + quinol and donor + spent are separately conserved.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
