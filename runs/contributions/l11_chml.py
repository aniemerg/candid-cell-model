"""One finite escort cohort delivers newly prenylated RAB7A to the GDP pool.

An unmodified Rab pulse competes with RhoA for GGPP. Each completed
modification adds two lipid equivalents to the Rab cohort. One escort
stays occupied from recruitment through delivery, independent of catalysis.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l05_ggtase import ggpp, ppi
from runs.contributions.l08_mcc import gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EscortDelivery(Component):
    source = (
        "P26374 row 220200 (IDA). PMID 10491170 Rab7/REP-1/RabGGTase "
        "ternary complex in vitro. Assume CHML (REP-2) can follow the same "
        "route. Lump two transfers into one completion, release two PPi "
        "and retain the active transferase. GDP preloaded. Assume successful "
        "targeting to the MON1-accessible pool and negligible escort loss. "
        "Set one T mean delivery, match the RhoA transfer scale per lipid "
        "at unit inputs and allocate at most two GGPP U per T at 1 U donor."
    )
    client: Stock = reads_amount(U)
    escort: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coproduct: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    docking = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(donor, capacity=ceiling * donor, grant=proportional)
    capture = cycle(
        rate=binding * client * escort,
        per_cycle=[spend(1, client), spend(1, escort), form(1, held)],
    )
    prenylate = cycle(
        rate=transfer * held * enzyme * donor,
        per_cycle=[spend(1, held), spend(2, donor), form(2, coproduct), form(1, modified)],
        publish_extent=True,
    )
    deliver = cycle(
        rate=docking * modified,
        per_cycle=[spend(1, modified), form(1, target), form(1, escort)],
        publish_extent=True,
    )


client = cell.stock(cytosol, "unmodified_rab7a", U)
free = cell.stock(cytosol, "available_chml", U)
bound = cell.stock(cytosol, "chml_unmodified_rab7a", U)
modified = cell.stock(cytosol, "chml_prenylated_rab7a", U)
enzyme = cell.stock(cytosol, "active_rabggtase", U)
delivery = EscortDelivery(
    client=client, escort=free, held=bound, enzyme=enzyme, donor=ggpp,
    coproduct=ppi, modified=modified, target=gdp,
)
supply = synthesis(enzyme, 0.1 * U / T, source="Assume balanced RabGGTase assembly at one U.")
loss = degradation(enzyme, 0.1 / T, source="Borrow GGTase-I synthetic 10 T lifetime.")
parts: tuple[Component, ...] = (delivery, supply, loss)
# A 0.5 U pulse could use all initial GGPP and needs two escort rounds.
start: dict[Stock, Quantity] = {
    client: 0 * U, free: 0.25 * U, bound: 0 * U, modified: 0 * U, enzyme: 1 * U,
}
