"""At fixed AGO2 and miR-106, compare available silencing complexes
with and without VAPA messages. Shared AGO2 is also required for let-7
loading. Count retained guide and scaffold once per occupied transcript.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ago2 import ago2
from runs.contributions.l09_turnover import Access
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


class Mir17Occupancy(VapaOccupancy):
    source = (
        "Reactome 99 R-HSA-8948582, PMID 22000013. Use the same "
        "AGO2 and TNRC6C representatives as miR-106. Compare mutually "
        "exclusive occupancy of one effective VAPA footprint, assuming "
        "equal binding rates without claiming equal affinities. Each "
        "additional bound message reduces available VAPA and temporarily "
        "retains a TNRC6C that could otherwise enter the miR-106 route."
    )


guide17, loaded17, ready17, bound17 = (
    cell.stock(cytosol, name, U) for name in (
        "mir17_guide", "ago2_mir17", "ago2_mir17_tnrc6c", "vapa_ago2_mir17_tnrc6c",
    )
)
route17 = Mir17Occupancy(guide=guide17, ago=ago2, scaffold=scaffold, loaded=loaded17,
                         ready=ready17, message=message, bound=bound17)


class Mir19aOccupancy(VapaOccupancy):
    source = (
        "Reactome 99 R-HSA-8948594, PMID 22000013. Select AGO2 and "
        "TNRC6C as for miR-17. Track first occupancy only to compare "
        "guide partition at finite VAPA without assuming site overlap. "
        "Subsequent occupancy of other sites is outside this cohort. "
        "Borrow unit-input loading and residence from the miR-106 route."
    )


guide19, loaded19, ready19, bound19 = (
    cell.stock(cytosol, name, U) for name in (
        "mir19a_guide", "ago2_mir19a", "ago2_mir19a_tnrc6c", "vapa_ago2_mir19a_tnrc6c",
    )
)
route19 = Mir19aOccupancy(guide=guide19, ago=ago2, scaffold=scaffold, loaded=loaded19,
                          ready=ready19, message=message, bound=bound19)
parts: tuple[Component, ...] = (
    route, route17, route19, Access(pool=message).named("vapa_message_access"),
    Access(pool=scaffold).named("tnrc6c_access"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (
        guide, scaffold, loaded, ready, message, bound, guide17, loaded17, ready17, bound17,
        guide19, loaded19, ready19, bound19,
    )
}
