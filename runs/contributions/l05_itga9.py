"""R-HSA-216068 PMID 9565552 identifies a distinct loop
in the third fibronectin type III repeat, separable from the
alphaVbeta3 footprint in adhesion assays. Track accessible sites
separately, one per eligible repeat. Borrow the alpha8 ER pairing
and transport model and its talin and ICAP1 ordering for beta1.
Vary folded alpha9 at fixed shared ER beta1. Follow nephronectin
receptor export and tenascin contacts. Count one beta1 after
dimerization, one coat unit while loaded and one talin in attached
and bound states. No inference of changing matrix synthesis.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l11_itga8 as assembly
from runs.contributions.l02_tenascin import TenascinContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlphaNineContact(TenascinContact):
    source = __doc__ + " Assume 1 T unit encounter, 2 T dwell and 3/T receptor access."


alpha, dimer, loaded, outbound, golgi, receptor, blocked, attached, site, bound = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_itga9", "er_itga9_itgb1", "copii_itga9_itgb1", "outbound_itga9_itgb1",
        "golgi_itga9_itgb1", "surface_itga9_itgb1", "itga9_itgb1_icap1",
        "itga9_itgb1_talin", "tnc_fn3_alpha9_site", "tnc_itga9_itgb1_talin",
    )
)
parts: tuple[Component, ...] = (
    assembly.CollagenReceptorAssembly(alpha=alpha, beta=assembly.beta, dimer=dimer).named("itga9_pair"),
    assembly.Budding(cargo=dimer, capacity=assembly.free, loaded=loaded, outbound=outbound,
                     arrived=golgi).named("itga9_export"),
    assembly.SurfaceDelivery(arrived=golgi, exposed=receptor).named("itga9_delivery"),
    assembly.AlphaElevenInhibition(tail=receptor, inhibitor=assembly.icap, blocked=blocked).named("itga9_icap"),
    assembly.TalinAttachment(tracks=assembly.filament, tail=receptor, talin=assembly.talin,
                             attached=attached).named("itga9_talin"),
    AlphaNineContact(site=site, engaged=attached, adhesion=bound),
    Access(pool=alpha).named("er_itga9_access"),
    synthesis(alpha, 0 * U / T, source="Optional folded alpha9 input."),
    degradation(alpha, 0.05 / T, source="Borrow 20 T orphan alpha8 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
