"""At fixed AGO2 and miR-106, compare available silencing complexes
with and without VAPA messages. Shared AGO2 is also required for let-7
loading. Count retained guide and scaffold once per occupied transcript.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ago2 import ago2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VapaOccupancy(Component):
    source = (
        "Reactome 99 R-HSA-8948641, PMID 22000013. Select AGO2 and "
        "TNRC6C as representatives for a single effective guide site. "
        "Assume mature miR-106 family guide and scaffold recruitment "
        "before target binding, rapid passenger disposal, 1 T unit-input "
        "binding and 1 T dissociation. Closed pulse without transcript "
        "decay. Binding alone assigns no protein effect or PTEN rescue."
    )
    guide: Stock = reads_amount(U)
    ago: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    load = cycle(rate=binding * ago * guide, per_cycle=[move(1, ago, loaded), spend(1, guide)])
    recruit = cycle(rate=binding * loaded * scaffold,
                    per_cycle=[move(1, loaded, ready), spend(1, scaffold)])
    detach = cycle(rate=release * ready, per_cycle=[move(1, ready, loaded), form(1, scaffold)])
    bind = cycle(rate=binding * ready * message,
                 per_cycle=[move(1, ready, bound), spend(1, message)], publish_extent=True)
    free = cycle(rate=release * bound, per_cycle=[move(1, bound, ready), form(1, message)])


guide, scaffold, loaded, ready, message, bound = (
    cell.stock(cytosol, name, U) for name in (
        "mir106_family_guide", "free_tnrc6c", "ago2_mir106", "ago2_mir106_tnrc6c",
        "vapa_mrna", "vapa_ago2_mir106_tnrc6c",
    )
)
route = VapaOccupancy(guide=guide, ago=ago2, scaffold=scaffold, loaded=loaded,
                      ready=ready, message=message, bound=bound)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (guide, scaffold, loaded, ready, message, bound)}
