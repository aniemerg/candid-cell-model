"""Conditional IHH precursor pulse through dual lipidation and export.

Count one C fragment per autocleavage and one cholesterol per resulting
N fragment. After HHAT transfer each exported N fragment additionally
holds a palmitoyl group. Follow shared coat use and SOAT1 substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_dhh import SterolTransfer
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l09_turnover import Access
from runs.contributions import l11_copii as coat
from runs.contributions.l11_hhat import DhhPalmitoylation, enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class IhhCleavage(SterolTransfer):
    source = (
        "Q14623 RHEA:59504. Single-use self-processing ER precursor. "
        "Borrow DHH 0.2/T at unit cholesterol, with 2/T access shared "
        "with precursor retirement. Protons buffered."
    )


class IhhAcylation(DhhPalmitoylation):
    source = (
        "R-HSA-8878266 and R-HSA-8878257. Transfer the DHH processing "
        "order and HHAT scale to IHH as a family approximation, 1 U "
        "donor midpoint and 1/T per fragment at unit enzyme and saturating "
        "donor. Assume one COPII slot and rapid Golgi processing."
    )


precursor, modified, detached, product, loaded, outbound, golgi, surface = (
    cell.stock(cytosol, "ihh_" + state, U) for state in
    ("er_intact", "cholesteryl_n", "cleaved_c", "dual_er", "copii", "outbound", "golgi", "surface")
)
parts: tuple[Component, ...] = (
    synthesis(precursor, 0 * U / T, source="Optional tissue-specific IHH pulse."),
    degradation(precursor, 0.05 / T, source="Borrow HHAT 20 T lifetime for intact chains only."),
    IhhCleavage(precursor=precursor, sterol=cholesterol, modified=modified, detached=detached),
    IhhAcylation(enzyme=enzyme, fragment=modified, donor=acyl_c, released=coa, product=product),
    coat.Budding(cargo=product, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("ihh_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("ihh_surface"),
    # Surface IHH is spent by the GPC3 route of l02_ihh_gpc3 and the
    # HHIP trap of l02_hhip_ihh. One policy for both, here.
    Access(pool=surface).named("surface_ihh_access"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (precursor, modified, detached, product, loaded, outbound, golgi, surface)
}
