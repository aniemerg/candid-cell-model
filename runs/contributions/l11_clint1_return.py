"""Follow epsinR-selected VTI1B through AP1 carrier uncoating.

Compare GAK occupancy and VTI1B-dependent IDS delivery with variable
HSPA8 input. Selected, detached and engaged hold one VTI1B and one
CLINT1/AP1A/clathrin site each. Engaged adds one GAK and HSPA8.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_clint1 import selected, adaptor, lattice, vti, epsin
from runs.contributions.l11_gak import active, hspa8, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SnareSorting(Component):
    source = (
        "Q14677 PMID 15371541 HeLa coated vesicle Vti1b sorting. "
        "Borrow l09_ap1_uncoat GAK-HSPA8 rates at the l11_clint1 "
        "single-site scale. Assume 1 T budding with permissive scission "
        "machinery, one ATP per clathrin site stripped and rapid "
        "return to fusion-available VTI1B. No inference of a specific "
        "direction between Golgi and endosomes."
    )
    selected: Stock = reads_amount(U)
    detached: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    gak: Stock = reads_amount(U)
    hsc: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    epsin: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    departure = parameter(1 / T, nonnegative=True)
    binding = parameter(2 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    bud = flow(source=selected, target=detached, rate=departure * selected)
    bind = cycle(rate=binding * detached * gak * hsc,
                 per_cycle=[move(1, detached, engaged), spend(1, gak), spend(1, hsc)])
    strip = cycle(rate=turnover * engaged * atp,
                  per_cycle=[move(1, engaged, cargo), form(1, adaptor), form(1, coat), form(1, epsin),
                             form(1, gak), form(1, hsc), move(1, atp, adp), form(1, pi)], publish_extent=True)


detached = cell.stock(cytosol, "clint1_vti1b_detached_carrier", U)
engaged = cell.stock(cytosol, "clint1_vti1b_gak_hspa8_carrier", U)
parts: tuple[Component, ...] = (
    Access(pool=selected).named("clint1_budding_or_escape"),
    SnareSorting(selected=selected, detached=detached, engaged=engaged, gak=active, hsc=hspa8,
                 cargo=vti, adaptor=adaptor, coat=lattice, epsin=epsin, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {detached: 0 * U, engaged: 0 * U}
