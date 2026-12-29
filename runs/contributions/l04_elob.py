"""Redistribute elongin B/C between transcription and client recognition.

Q15370 GO:0006368 and GO:0031462. In vitro competition between VHL
and elongin A for B/C (PMID 7660122) suggests a shared mobile pair.
Transfer the competition hypothesis to the existing CPX-2217 ligase.
Track one pair per intact ligase, including its bound-client state.
Only idle complexes exchange. Keep l09_fem1a supply and loss as sole
birth and retirement routes for complete ligases including their pairs.
Assume fast nucleocytosolic shuttling relative to the 2 T mean release
time and reuse the ligase docking scale for assembly. No effect on
elongation speed is inferred. Follow optional FEM1A client tagging.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_fem1a as ligase, l09_turnover as turnover
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ElonginExchange(Component):
    source = "Q15370. Assume a reversibly exchangeable ELOB-ELOC pair."
    pair: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    recycling = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(
        rate=binding * pair * partner,
        per_cycle=[spend(1, pair), spend(1, partner), form(1, complexed)],
    )
    release = cycle(
        rate=recycling * complexed,
        per_cycle=[spend(1, complexed), form(1, partner), form(1, pair)],
    )


pair = cell.stock(cytosol, "mobile_elob_eloc", U)
remainder = cell.stock(cytosol, "fem1a_sets_without_elongins", U)
eloa = cell.stock(nucleus, "available_eloa", U)
assembled = cell.stock(nucleus, "elongin_abc", U)
parts: tuple[Component, ...] = (
    turnover.Access(pool=pair).named("elob_access"),
    ElonginExchange(pair=pair, partner=remainder, complexed=ligase.active).named("fem1a_exchange"),
    ElonginExchange(pair=pair, partner=eloa, complexed=assembled).named("eloa_exchange"),
)
# All tracked B/C initially in ligase, with equal competing ELOA capacity.
start: dict[Stock, Quantity] = {pair: 0 * U, remainder: 0 * U, eloa: 0.5 * U, assembled: 0 * U}
