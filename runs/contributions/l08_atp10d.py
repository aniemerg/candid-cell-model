"""ATP10D Q9P241 PMID 30530492. J Lipid Res 2024 S0022-2275(24)00013-0
reports metabolism of C12-GlcCer after plasma membrane flipping. Extend
that direction to the pooled lipid. GLTP access to the inner leaflet is
a hypothesis as for lysosomes, not a demonstrated handoff.

At fixed CDC50A compare ATP10A delivery and Golgi GBA2 turnover with
and without ER ATP10D. Count one partner per intact heterodimer across
all trafficking states. Include both surface leaflets and occupied GLTP
in the existing GlcCer balance.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import l11_copii as coat
from runs.contributions.l05_atp8b2 import SurfaceFlip
from runs.contributions.l08_atp10a import FlippaseAssembly, partner
from runs.contributions.l08_gltp import GltpExchange, free, bound
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlcCerFlip(SurfaceFlip):
    source = (
        "Borrow ATP10A surface arrival 0.5/T and effective lipid "
        "transfer 1/(U² T). Assume one ATP hydrolysis per GlcCer."
    )


chain = cell.stock(cytosol, "er_atp10d", U)
er, loaded, outbound, golgi, active = (
    cell.stock(cytosol, stage + "_atp10d_cdc50a", U)
    for stage in ("er", "loaded", "outbound", "golgi", "surface")
)
outer = cell.stock(cytosol, "pm_outer_glccer", U)
inner = cell.stock(cytosol, "pm_inner_glccer", U)
parts: tuple[Component, ...] = (
    Access(pool=partner).named("cdc50a_assembly_access"),
    FlippaseAssembly(catalytic=chain, partner=partner, assembled=er).named("atp10d_assembly"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("atp10d_export"),
    GlcCerFlip(golgi=golgi, active=active, outer=outer, inner=inner,
               atp=atp_c, adp=adp_c, pi=phosphate_c),
    GltpExchange(free=free, occupied=bound, membrane=inner).named("surface_gltp"),
    synthesis(chain, 0 * U / T, source="Optional folded ATP10D delivery."),
    degradation(active, 0.1 / T, source="Borrow ATP10A 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {
    p: 0 * U for p in (chain, er, loaded, outbound, golgi, active, outer, inner)
}

parts = (*parts, *shared_draws(outer))
