"""Q9UIQ6 and PMID 25408552 support human zinc-dependent cleavage
of cyclic peptide substrates. PMID 10644714 supports stimulated IRAP
surface traffic in 3T3-L1 adipocytes. Assume a compatible surface
oxytocin pulse. Compare OXTR binding at matched vesicle IRAP with
different AS160 occupancy. Add surface to the IRAP balance and cut
to external, OXTR-bound and internal ligand for oxytocin balance.
PMID 29449567 row 2433 hepatocyte 41.059/40.265 h half-lives give
neither turnover of free vesicle sites nor a conversion to T.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_oxtr import ligand
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_as160 import irap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class IrapDisplay(Component):
    source = (
        "Select stimulated traffic of AS160-free IRAP sites. Assume "
        "one active zinc site per exposed IRAP tail equivalent. Borrow "
        "OXTR uptake scale 1/T for both directions. Assume dilute "
        "encounter 1/(U T) with unbound ligand. Buffer water, retain "
        "disulfide across the hydrolyzed N-terminal bond and exclude "
        "opened product from rebinding. No free cysteine released."
    )
    reserve: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    delivery = parameter(1 / T, nonnegative=True)
    retrieval = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    expose = flow(source=reserve, target=enzyme, rate=delivery * reserve)
    recycle = flow(source=enzyme, target=reserve, rate=retrieval * enzyme)
    open_ring = flow(source=substrate, target=product, rate=activity * enzyme * substrate)


surface = cell.stock(cytosol, "surface_active_lnpep", U)
cut = cell.stock(cytosol, "external_opened_oxytocin", U)
parts: tuple[Component, ...] = (
    IrapDisplay(reserve=irap, enzyme=surface, substrate=ligand, product=cut),
    Access(pool=irap).named("vesicle_irap_access"),
    Access(pool=ligand).named("external_oxytocin_access"),
    synthesis(irap, 0 * U / T, source="Preserve optional AS160 vesicle pulse."),
    degradation(irap, 0.1 / T, source="Assume 10 T free vesicle lifetime."),
)
start: dict[Stock, Quantity] = {surface: 0 * U, cut: 0 * U}
