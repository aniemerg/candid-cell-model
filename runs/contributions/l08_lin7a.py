"""A polarized Kir2.3 cohort, separate from the LIN7B surface tracer.

R03 CPX-7744, Complex properties (inferred ECO:0005547). PMID 17913842,
MDCK cells, links the Lin-7/CASK L27 interaction to surface stabilization
of Kir2.3 and reports partial overlap of displaced channels with Rab11.
Borrow this direction for LIN7A. Neither paralog selectivity nor a Mint1
requirement is resolved. RAB11B return is a pooled approximation.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l08_lin7b import LinRetention, core
from runs.contributions.l11_recycling import EndocyticRecycling
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Lin7aRetention(LinRetention):
    source = (
        "CPX-7744. Borrow LIN7B effective site stoichiometry and binding rates "
        "for LIN7A. Competition is through the finite shared CASK-Mint1 pool. "
        "Model only the scaffolding function, no assumed kinase requirement."
    )


class ChannelUptake(Component):
    source = (
        "PMID 17913842. Assume unretained channels enter endosomes on the "
        "same 2.5 T timescale as RAB11B return. Give both LIN7 variants "
        "proportional access to two core turnovers per T as for cargo."
    )
    available: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    turnover = parameter(0.4 / T, nonnegative=True)
    access = share(available, capacity=ceiling * available, grant=proportional)
    uptake = flow(source=surface, target=internal, rate=turnover * surface, publish_total=True)


lin = cell.stock(cytosol, "available_lin7a", U)
vacant = cell.stock(cytosol, "lin7a_scaffold_sites", U)
retained = cell.stock(cytosol, "lin7a_retained_kir23", U)
surface = cell.stock(cytosol, "surface_free_kir23", U)
internal = cell.stock(cytosol, "endosomal_kir23", U)
retention = Lin7aRetention(core=core, lin=lin, vacant=vacant, cargo=surface, retained=retained)
traffic = ChannelUptake(available=core, surface=surface, internal=internal)
recycle = EndocyticRecycling(inside=internal, exposed=surface).named("kir23_return")
parts: tuple[Component, ...] = (retention, traffic, recycle)
# Optional polarized pulse. Seed 1 U each of shared core, lin and surface.
# Include both variants' vacant and occupied sites when counting cores.
start: dict[Stock, Quantity] = {
    lin: 0 * U, vacant: 0 * U, retained: 0 * U, surface: 0 * U, internal: 0 * U,
}
