"""R-HSA-70420. Compare GLUT1-accessible glucose pulses at
matched HK1 background with and without HK3. Each trapped hexose
adds a G6P for GPI or G6PD and retains the phosphate transferred
from one ATP. Distinguish substrate inhibition from ATP limitation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_trarg1 import glucose
from runs.contributions.l10_agl import g6p
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TypeThreeHexokinase(Component):
    source = (
        "P52790 PMID 40578472 recombinant human HK3 glucose "
        "Km 53 micromolar and full-length Ki 11 mM. Illustrative "
        "1 mM/U. Approximate N-terminal inhibition as independent "
        "of ATP. Borrow l08_gck 0.5 U ATP midpoint and 1/T turnover. "
        "Initial low G6P, buffered Mg and protons."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    km = parameter(0.053 * U, within=(0.001, 1000))
    ki = parameter(11 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    trap = cycle(rate=turnover * enzyme * sugar / (km + sugar + sugar * sugar / ki)
                 * atp / (0.5 * U + atp),
                 per_cycle=[move(1, sugar, product), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_full_length_hk3", U)
parts: tuple[Component, ...] = (
    TypeThreeHexokinase(enzyme=active, sugar=glucose, product=g6p, atp=atp_c, adp=adp_c),
    synthesis(active, 0 * U / T, source="Optional HK3-positive cohort."),
    degradation(active, 0.1 / T, source="Borrow ADPGK mean lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
