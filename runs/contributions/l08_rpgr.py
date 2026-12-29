"""Q92834. PMID 20631154 Fig 3 shows approximately fivefold
increased Rab8A nucleotide loading with purified RPGR, comparable
to Rabin8. Assume the RPGRIP1L-retained fraction can reach the
shared preciliary GDP-bound pool. Do not infer complex-dependent
catalytic activation. Other RPGR states are spatially excluded.

Compare PKD2 delivery and INPP5E unloading at matched RPGR supply
as RPGRIP1L competes for RPGR. Count receptor across free, retained,
RPGRIP1-bound and PDE6D-bound states. Each GTP loaded displaces
one GDP. Keep a single hydrolysis route in l08_rabin8.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_rpgrip1l import free, bound
from runs.contributions import l08_rabin8 as rab
from runs.protein_turnover import degradation, synthesis


class LocalRabLoading(Component):
    source = (
        "Use Rabin8 dilute coefficient 1/(U² T) as a proxy. The assay "
        "loading ratio is neither an absolute rate nor a second gain. "
        "Treat preciliary encounters as rapid across the ciliary base."
    )
    retained: Stock = reads_amount(U)
    quiet: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=exchange * retained * quiet * donor,
                 per_cycle=[move(1, quiet, ready), move(1, donor, released)], publish_extent=True)


parts: tuple[Component, ...] = (
    LocalRabLoading(retained=bound, quiet=rab.resting, ready=rab.active,
                    donor=rab.gtp, released=rab.gdp),
    synthesis(free, 0 * U / T, source="Optional additional ciliary RPGR arrival."),
    degradation(free, 0.1 / T, source="Assume free lifetime as for basal Rabin8, stable while bound."),
)
start: dict[Stock, Quantity] = {}
