"""MAR05328. PMC7929514 Fig 1 human EAAT3 in oocytes,
wild-type apparent aspartate Km 39 ± 7 µM. Use 39/97 U on
the l08_eaat3 scale. Retain the full EAAT coupling cycle
despite the single sodium in the simplified reconstruction.

MAR07639. PMC11113519 cites human fibroblast evidence for
D-aspartate uptake. Borrow the L-aspartate scale and coupling
stoichiometry for D-aspartate. Compare L-aspartate available to
DARS1 as the D-isomer competes for the remaining sites. Track D
molecules on either side separately without assuming delivery to
peroxisomal DDO or use for tRNA charging.

Compare DARS1 charging and CAD substrate with equal exterior
aspartate and varied glutamate. Every entry brings three Na,
one proton and one aspartate while returning one potassium.
No inference of surface sites from hepatocyte totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_aspg import asp
from runs.contributions.l08_eaat3 import carrier, pools
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AspartatePassage(Component):
    source = (
        "Reserve EAAT3 glutamate occupancy first. Apply the same ion "
        "midpoints, 1.6/T capacity, maintained inward drive and carrier "
        "renewal as the glutamate route. Omit uncoupled currents."
    )
    sites: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    do: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    half = parameter((39 / 97) * U, within=(0.001, 1000))
    turnover = parameter(1.6 / T, nonnegative=True)
    _free = sites / (1 + glu / ((62 / 97) * U))
    _ions = no / (no + 3 * U) * ki / (ki + 2 * U) * ho / (ho + 1 * U)
    _rate = turnover * _free * _ions / (half + bath + do)
    take_d = cycle(
        rate=_rate * do,
        per_cycle=[move(1, do, di), move(3, no, ni), move(1, ho, hi), move(1, ki, ko)],
        publish_extent=True,
    )
    uptake = cycle(
        rate=_rate * bath,
        per_cycle=[move(1, bath, cyt), move(3, no, ni), move(1, ho, hi), move(1, ki, ko)],
        publish_extent=True,
    )


d_out = cell.stock(cytosol, "d_aspartate_outside", U)
d_in = cell.stock(cytosol, "d_aspartate", U)
outside = cell.stock(cytosol, "aspartate_outside", U)
route = AspartatePassage(sites=carrier, glu=pools.outside, bath=outside, cyt=asp, di=d_in, do=d_out,
                         no=pools.sodium_out, ni=pools.sodium_in, ho=pools.h_out,
                         hi=pools.h_in, ko=pools.potassium_out, ki=pools.potassium_in)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {outside: 0 * U, d_in: 0 * U, d_out: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=d_out).named("bl_l08_eaat3_asp_d_out_access"),
    SharedDemand(pool=outside).named("bl_l08_eaat3_asp_outside_access"),
)
# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=d_in).named("bl_l08_eaat3_asp_d_in_access"),
)
