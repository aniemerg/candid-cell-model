"""O96008, Reactome R-HSA-1268022. Each translated chain must
pass through an existing pore and SAM, then consume one remaining
partner set in l03_samm50. Model independent entry sites within
TOM dimers. Count one barrel per pore, including occupied sites.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l03_tom_transit import free, tom
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


message = cell.stock(cytosol, "tomm40_mrna", U)
engaged = cell.stock(cytosol, "tomm40_ribosomes", U)
# PMID 29449567 Data 2 row 4995. Nondividing hepatocyte total
# half-lives 186.032 and 164.486 h. Approximate free pore lifetime
# by that mean at the illustrative 10 min/T of l03_samm50.
loss = 0.693147 / (175.259 * 6 * T)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=tom).named("translate_tomm40"),
    degradation(free, loss, source="Assume intact idle sites retire together. Protect engaged sites."),
)
# With SAM partners present, compare TIMM23 delivery at fixed
# initial pores. Each completed barrel adds one site after its
# own transit. Deduct loss only once from the total pore count.
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U}
