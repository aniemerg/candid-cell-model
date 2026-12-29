"""P34741. Does surface syndecan retain a mobile dendritic scaffold?

PMID 9660869 supports SDC2 tail binding the CASK PDZ domain.
PMC2132915 links PDZ engagement to rat spine maturation without
assigning that phenotype solely to CASK. Assume the tail remains
accessible on mature human SDC2 and a PDZ site remains exposed on
either Mint1 core or LIN7A-loaded core. Freeze LIN7 exchange during
residence and exclude membrane-tethered scaffolds from mobile
NR2B vesicle capture on spatial grounds. No spine phenotype assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l08_lin7a import core, vacant
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DendriticAnchor(ProteoglycanRetention):
    source = "Assume one tail per core and borrow LIN7 cargo encounter and 4 T residence."


tail, pair, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_sdc2_tail", "sdc2_cask_mint1", "sdc2_cask_mint1_lin7a",
))
parts: tuple[Component, ...] = (
    Access(pool=tail).named("sdc2_surface_access"),
    DendriticAnchor(core=tail, partner=core, bound=pair).named("sdc2_core"),
    DendriticAnchor(core=tail, partner=vacant, bound=loaded).named("sdc2_lin7a"),
    synthesis(tail, 0 * U / T, source="Conditional mature SDC2 surface delivery."),
    degradation(tail, 0.02 / T, source="Assume slow free removal over 50 T like KIF17."),
)
# Compare KIF17 deliveries at fixed scaffold input across SDC2
# amounts. Both bound states retain one SDC2 and one Mint1 core,
# with a LIN7A site only in loaded.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
