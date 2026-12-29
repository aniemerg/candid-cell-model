"""Q6MZM0, RHEA:11148. PMID 31125343 supports copper-dependent
ferroxidase activity. Restrict to a surface-accessible HEPHL1 cohort.
No obligatory interaction with ferroportin or coexpression with CP.
Draw on l01_dmt1 ferrous allocation and l06_loxl2 external oxygen.
Lower Fe(II) availability affects DMT1 entry and the existing feedback
on ferroportin export. Keep oxygen separate from cytosolic stocks.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_cp import ferric, ferrous, oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ZyklopenOxidation(Component):
    source = (
        "Borrow CP 0.25/(U² T) effective rate, linear in Fe(II) "
        "at low supply. Four ions oxidized per O2. Surface enzyme "
        "includes copper loading. Protons and water buffered."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    oxidize = cycle(rate=activity * enzyme * donor * oxygen,
                    per_cycle=[move(4, donor, product), spend(1, oxygen)],
                    publish_extent=True)


active = cell.stock(cytosol, "surface_holo_hephl1", U)
parts: tuple[Component, ...] = (
    ZyklopenOxidation(enzyme=active, donor=ferrous, product=ferric, oxygen=oxygen),
    synthesis(active, 0 * U / T, source="Optional surface pulse only."),
    degradation(active, 0.1 / T, source="Borrow CP 10 T mean surface lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
