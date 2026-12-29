"""R-HSA-388855, doi:10.1038/s41421-024-00724-6. Resolve the Gi
alternative to Gq at the existing PrRP20:PRLHR state. Select the
shared Gi1 heterotrimer as representative. No new ligand capture.
Compare PLC input and Gi1 availability for GPR88 at equal surface
receptor and varied Gi1 supply. The ternary holds one receptor,
one PrRP20, one GDP, one alpha and one beta-gamma. Reuse the
Gi1 hydrolysis step without disassembling the GTP heterotrimer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_gpr88 import resting, active
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_prlh import bound, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PrlhrGi(Component):
    source = (
        "Match the GDP-retaining Gq model 1/(U T) capture and "
        "exchange, 1/T escape. No inferred coupling preference."
    )
    receptor: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    load = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=association * receptor * trimer,
                 per_cycle=[move(1, receptor, held), spend(1, trimer)])
    escape = cycle(rate=release * held,
                   per_cycle=[move(1, held, receptor), form(1, trimer)])
    signal = cycle(rate=load * held * donor, publish_extent=True,
                   per_cycle=[move(1, held, receptor), form(1, active), move(1, donor, displaced)])


held = cell.stock(cytosol, "prrp20_prlhr_gi1_gdp", U)
parts: tuple[Component, ...] = (
    Access(pool=held).named("prlhr_gi1_access"),
    PrlhrGi(receptor=bound, trimer=resting, held=held, active=active, donor=gtp, displaced=gdp),
)
start: dict[Stock, Quantity] = {held: 0 * U}
