"""Q5VT06. PMID 19052644, growing procentriole tubule stability
independent of initiation by CPAP and SAS6. Apply to the uncommitted
CPAP wall cohort only. CAP350 stabilizes the tubule, with no inferred
change to CPAP proteolysis. Use l01_cenpj precursor inputs or fully
tracer-loaded walls. Liver copies (PMID 35579278) cannot set local U.

At fixed CEP135 supply vary local CAP350. Compare cartwheel completion
and GDP-tubulin return. Each loss leaves the CPAP wall missing one
dimer and returns that dimer with beta GDP. Reuse requires exchange
before another capture and hydrolysis. No reversal of phosphate release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_cenpj import precursor, wall
from runs.contributions.l01_tbcb import resting
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WallInstability(Component):
    source = (
        "Rapid equilibrium with excess local CAP350, half protection "
        "at 1 U. Assume an exposed terminal dimer lifetime of 2 T "
        "by analogy to escape from CPAP capture. Restrict loss to "
        "the last dimer during the short pre-cartwheel window."
    )
    local: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    loss = parameter(0.5 / T, nonnegative=True)
    shed = cycle(rate=loss * loaded * half / (half + local),
                 per_cycle=[move(1, loaded, vacant), form(1, returned)], publish_extent=True)


local = cell.stock(cytosol, "centriolar_cep350", U)
parts: tuple[Component, ...] = (
    WallInstability(local=local, loaded=wall, vacant=precursor, returned=resting),
    Access(pool=wall).named("cenpj_wall_access"),
)
start: dict[Stock, Quantity] = {local: 0 * U}
