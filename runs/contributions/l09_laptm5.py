"""Q13571. PMID 17116753, association in HEK293T and sorting
in mammalian cells. Conditional hematopoietic LAPTM5 pulse. GGA3
ubiquitin contacts the cargo UIM independently of GAT binding.
Assume the VPS18 product is an eligible mobile adaptor and that
its tag survives recycling. No assignment of GGA3 tagging to NEDD4.
Trace the ubiquitination-independent cargo route only, so active
NEDD4 is a binding partner here without a prescribed transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vps18 import modified
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LysosomalSorting(Component):
    source = (
        "Index Golgi patches by cytosolic faces as in NAGPA. Assume "
        "one ligase and one Ub-GGA3 per LAPTM5, borrow GATOccupancy "
        "1/(U T) recruitment and 0.5/T escape. Lump carrier transit "
        "and partner release into 1 T as in IDS delivery."
    )
    cargo: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * cargo * partner, per_cycle=[move(1, cargo, held), spend(1, partner)])
    release = cycle(rate=escape * held, per_cycle=[move(1, held, cargo), form(1, partner)])
    sort = cycle(rate=recruitment * held * adaptor,
                 per_cycle=[move(1, held, carrier), spend(1, adaptor)])
    deliver = cycle(rate=transit * carrier,
                    per_cycle=[move(1, carrier, arrived), form(1, partner), form(1, adaptor)],
                    publish_extent=True)


cargo, nedd4, held, carrier = (
    cell.stock(cytosol, name, U) for name in (
        "golgi_laptm5", "sorting_active_nedd4", "laptm5_nedd4", "laptm5_nedd4_ub_gga3",
    )
)
arrived = cell.stock(lysosome, "membrane_laptm5", U)
parts: tuple[Component, ...] = (
    LysosomalSorting(cargo=cargo, partner=nedd4, held=held, adaptor=modified,
                     carrier=carrier, arrived=arrived).named("laptm5_delivery"),
    Access(pool=nedd4).named("sorting_nedd4_access"),
    Access(pool=held).named("laptm5_pair_access"),
    synthesis(nedd4, 0 * U / T, source="Optional pulse of sorting-competent NEDD4."),
    degradation(nedd4, 0.1 / T, source="Borrow VPS18 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, nedd4, held, carrier, arrived)}
