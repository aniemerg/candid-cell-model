"""Q8N2S1. PMC3581912 human dermal fibroblasts support LTBP4
interaction with fibulin-5 and linear elastin deposition. Follow the
structural branch independently of latent TGF-beta. Supply available
microfibril-associated LTBP4 opportunities, distinct from the integrin
epitope of FBN1. One effective tropoelastin patch carries no implied
number of crosslinkable lysines. Existing chemical inputs stay separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_loxl1 import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ElasticDeposition(Component):
    source = (
        "Assume reversible 1:1 capture of fibulin-5 on matrix LTBP4 "
        "before local deposition, 1 T encounters at unit inputs and "
        "2 T escape. Count spent positions as retained LTBP4 even "
        "after proteolysis of the resulting elastin patch."
    )
    scaffold: Stock = reads_amount(U)
    fibulin: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(held, capacity=limit * held, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assembly = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * scaffold * fibulin,
                 per_cycle=[move(1, scaffold, held), spend(1, fibulin)])
    detach = cycle(rate=off * held,
                   per_cycle=[move(1, held, scaffold), form(1, fibulin)])
    deposit = cycle(rate=assembly * held * cargo,
                    per_cycle=[move(1, held, retained), move(1, cargo, deposited)], publish_extent=True)


scaffold, fibulin, held, cargo, retained = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "matrix_available_ltbp4", "secreted_fbln5", "matrix_ltbp4_fbln5",
        "tropoelastin_patch_precursor", "matrix_used_ltbp4",
    )
)
parts: tuple[Component, ...] = (
    ElasticDeposition(scaffold=scaffold, fibulin=fibulin, held=held, cargo=cargo,
                      deposited=site, retained=retained),
)
# Compare LOXL1 capture and MMP12 occupancy at equal cargo with varied
# LTBP4. Each deposition commits one fibulin and one scaffold position.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
