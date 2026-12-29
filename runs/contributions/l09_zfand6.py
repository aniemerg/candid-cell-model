"""Q6FIF0. PMID 21810480 reports AWP1 binding and increased
TRAF2 K48 modification in an elevated AWP1 context. PMID 11907583
supports c-IAP1-driven TRAF2 disposal separately. Select a conditional
overlap with both regulatory inputs available. Their simultaneous
action is a hypothesis. No stable ternary complex inferred. Compare
MLST8 modification and PEX5 recycling at matched donor availability.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_pex5 import zfand6
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_traf2 import traf2, donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrafCommitment(Component):
    source = (
        "Assume c-IAP1-accessible fraction scales with active c-IAP1 "
        "at 1 U midpoint. Select transient AWP1 association there, "
        "1 T unit encounter, 2 T escape. One donor package for a "
        "K48 chain in 1 T at unit donor and ligase. Assume protection "
        "from basal loss and exclusion from MLST8 while engaged."
    )
    adaptor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=encounter * adaptor * client * enzyme / (1 * U + enzyme),
                 per_cycle=[move(1, client, held), spend(1, adaptor)])
    release = cycle(rate=escape * held, per_cycle=[move(1, held, client), form(1, adaptor)])
    tag = cycle(rate=transfer * enzyme * package * held,
                per_cycle=[move(1, held, tagged), spend(1, package), form(1, adaptor)],
                publish_extent=True)


ciap1, held, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "available_active_ciap1", "awp1_traf2", "k48_traf2", "proteasome_traf2", "traf2_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    TrafCommitment(adaptor=zfand6, enzyme=ciap1, client=traf2, held=held, package=donor, tagged=tagged),
    Access(pool=traf2).named("traf2_access"),
    Access(pool=held).named("awp1_traf2_access"),
    synthesis(ciap1, 0 * U / T, source="Optional c-IAP1 competent cohort."),
    degradation(ciap1, 0.1 / T, source="Borrow TRAF2 10 T lifetime."),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_traf2"),
    Process(bound=busy, free=free, products=products).named("process_traf2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ciap1, held, tagged, busy, products)}
