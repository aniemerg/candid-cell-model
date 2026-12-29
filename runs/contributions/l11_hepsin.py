"""Compare MET occupancy and HGFAC engagement at fixed extracellular
pro-HGF and varying active hepsin. Count both bound precursor pools
in total HGF and one hepsin per hepsin complex. Product remains a
single ligand equivalent after cleavage into linked chains.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_hgfac import HgfConversion, precursor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_srpx2 import hgf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceHgfConversion(HgfConversion):
    source = (
        "P05981 R-HSA-6800200 FEBS Lett PII S0014579305002498 "
        "soluble hepsin ectodomain converts pro-HGF to two-chain HGF. "
        "Assume accessible membrane-localized mature enzyme in a "
        "shared extracellular compartment. Hold endogenous inhibitors "
        "implicit in available enzyme. Use HGFAC unit encounter, "
        "2 T escape and 1 T cleavage as matched rates only."
    )


active = cell.stock(cytosol, "surface_active_hepsin", U)
held = cell.stock(cytosol, "hepsin_pro_hgf", U)
parts: tuple[Component, ...] = (
    SurfaceHgfConversion(enzyme=active, precursor=precursor, held=held, product=hgf),
    Access(pool=precursor).named("pro_hgf_access"),
    Access(pool=active).named("hepsin_access"),
    Access(pool=held).named("hepsin_pro_hgf_access"),
    synthesis(active, 0 * U / T, source="Optional mature surface hepsin cohort."),
    degradation(active, 0.05 / T, source="Borrow HGFAC free lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, held: 0 * U}
