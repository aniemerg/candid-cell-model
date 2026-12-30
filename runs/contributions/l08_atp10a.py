"""O60312 PMID 25947375, human cell localization and fluorescent
lipid uptake support CDC50A-dependent trafficking and PC flipping.
Restrict to PC. Compare ABCA1 outward transfer at matched ATP8B2
and outer PC with and without ATP10A. Include both leaflets and
exported PC. Each active pump retains one CDC50A until retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import l11_copii as coat
from runs.contributions.l05_atp8b2 import SurfaceFlip, inner, outer
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FlippaseAssembly(Component):
    source = (
        "Assume a dedicated pulse of ER chains without exchange with "
        "previously assembled pumps. At unit inputs pair in 1 T. "
        "Only competent heterodimers enter the common coat route."
    )
    catalytic: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=association * catalytic * partner,
                 per_cycle=[spend(1, catalytic), spend(1, partner), form(1, assembled)])


chain = cell.stock(cytosol, "er_atp10a", U)
partner = cell.stock(cytosol, "er_available_cdc50a", U)
er, loaded, outbound, golgi, active = (
    cell.stock(cytosol, stage + "_atp10a_cdc50a", U)
    for stage in ("er", "loaded", "outbound", "golgi", "surface")
)
# Borrow ATP8B2 delivery 0.5/T and 1/(U² T) activity, one ATP per PC.
route = SurfaceFlip(golgi=golgi, active=active, outer=outer, inner=inner,
                    atp=atp_c, adp=adp_c, pi=phosphate_c).named("atp10a_flip")
parts: tuple[Component, ...] = (
    FlippaseAssembly(catalytic=chain, partner=partner, assembled=er),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("atp10a_export"),
    route,
    *(synthesis(p, 0 * U / T, source="Optional folded ER cohort.") for p in (chain, partner)),
    degradation(active, 0.1 / T, source="Borrow ATP8B2 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {
    p: 0 * U for p in (chain, partner, er, loaded, outbound, golgi, active)
}

parts = (*parts, *shared_draws(active))
