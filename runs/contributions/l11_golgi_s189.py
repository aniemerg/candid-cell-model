"""Compare PLK1 recovery to gravin with transfer on and off.
Both products retain Rab1A-GTP, GM130, GRASP65 and six substrate
phosphates. Only loaded retains PLK1 with its activation mark.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_golgi_plk1 import docked, free
from runs.contributions.l11_mitotic_gm130 import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DockedPoloTransfer(Component):
    source = (
        "R-HSA-2214351 PMIDs 15678101 and 20937827. Distinguish "
        "CDK1-primed matrix from uncomplexed l11_grasp65_bridge "
        "substrate. Add S189 alone and retain bound kinase. Assume "
        "1/T transfer at 1 U ATP and subsequent escape at existing "
        "0.5/T. No new bridge or polo recruitment to this product "
        "within the pulse. Omit matrix reset."
    )
    substrate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=activity * substrate * atp,
                 per_cycle=[move(1, substrate, modified), move(1, atp, adp)], publish_extent=True)
    escape = cycle(rate=release * modified,
                   per_cycle=[move(1, modified, released), form(1, enzyme)], publish_extent=True)


loaded = cell.stock(cytosol, "six_marks_gorasp1_golga2_rab1a_gtp_plk1", U)
released = cell.stock(cytosol, "six_marks_gorasp1_golga2_rab1a_gtp", U)
parts: tuple[Component, ...] = (
    Access(pool=docked).named("primed_matrix_polo_access"),
    DockedPoloTransfer(substrate=docked, modified=loaded, released=released,
                       enzyme=free, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {loaded: 0 * U, released: 0 * U}
