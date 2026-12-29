"""Reversible ER lumen SUMF1:SUMF2 occupancy.

Q8NBJ7 and PMID 15962010 report heterodimerization and suppression
of SUMF1-dependent sulfatase enhancement. Treat bound SUMF1 as fully
unavailable as a limiting case. Neither complete inhibition nor an
ARSI-specific effect is established. SUMF2 has no catalytic step.
Only free factors turn over. Count one of each per dimer and retain
bound copper on dissociation. Compare ARSI maturation and sulfur release
during equal precursor pulses with different SUMF2 inputs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_sumf1 import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SulfataseModulator(Component):
    source = "Assume 1 T residence, equal association and escape hazards at 1 U free partner."
    enzyme: Stock = reads_amount(U)
    modulator: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * enzyme * modulator,
                 per_cycle=[move(1, enzyme, pair), spend(1, modulator)], publish_extent=True)
    release = cycle(rate=off * pair, per_cycle=[move(1, pair, enzyme), form(1, modulator)])


# Follow l11_sumf1's ER lumen indexing.
free = cell.stock(cytosol, "er_free_sumf2", U)
pair = cell.stock(cytosol, "er_copper_sumf1_sumf2", U)
parts: tuple[Component, ...] = (
    SulfataseModulator(enzyme=enzyme, modulator=free, pair=pair),
    Access(pool=enzyme).named("sumf1_access"),
    Access(pool=free).named("sumf2_access"),
    synthesis(free, 0 * U / T, source="Optional SUMF2 delivery to ER."),
    degradation(free, 0.1 / T, source="Assume same 10 T lifetime as free SUMF1."),
)
start: dict[Stock, Quantity] = {free: 0 * U, pair: 0 * U}
