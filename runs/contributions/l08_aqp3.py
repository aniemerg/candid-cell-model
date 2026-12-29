"""Q92482 RHEA:29675. Human erythrocyte flux (PMID 12239222)
supports facilitated glycerol transport. Transfer the passive mechanism
to an optional basolateral epithelial cohort, leaving water implicit.

An external pulse can feed GK and then GPAT4. Conversely LIPE and PGP
supply glycerol for export. Net transport alone conserves cytosolic
plus external glycerol, irrespective of GK flux or ATP availability.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_lipe import glycerol
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycerolPore(Component):
    source = (
        "Assume equal effective volumes, buffered pH and dilute passive "
        "exchange. Choose 0.5/(U T) per open protomer so a 1 U channel "
        "cohort relaxes an isolated glycerol difference in 1 T."
    )
    pore: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    permeability = parameter(0.5 / (U * T), nonnegative=True)
    entry = flow(source=external, target=internal, rate=permeability * pore * external,
                 publish_total=True)
    exit = flow(source=internal, target=external, rate=permeability * pore * internal,
                publish_total=True)


active = cell.stock(cytosol, "basolateral_aqp3_pores", U)
outside = cell.stock(cytosol, "external_glycerol", U)
route = GlycerolPore(pore=active, external=outside, internal=glycerol)
parts: tuple[Component, ...] = (
    route, Access(pool=glycerol).named("free_glycerol_access"),
    synthesis(active, 0 * U / T, source="Optional epithelial surface cohort."),
    degradation(active, 0.1 / T, source="Assume ten exchange times of residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, outside: 0 * U}
