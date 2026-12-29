"""At matched TYMP input compare GAPDH substrate with and without
DERA. PNP competes for the one-phosphate. Count five carbons across
a pentose or one triose plus one C2 fragment. All phosphate remains
on the pentose or GAP. Keep the C2 pool separate from matrix ETNPPL.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from cellmodel import Flow, control, reads_flow
from runs.contributions.l05_pgm2 import active as pgm2, partition, ribose, r5p, g1p, g6p
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_fbp2 import gap
from runs.contributions.l10_tymp import sugar
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DeoxypentoseCleavage(Component):
    source = (
        "Human DERA Q9Y315 PMID 25229427, reversible balance MAR04398. "
        "NCBI cd05799 for PGM2. Borrow l05_pgm2 tenfold bias to 5-P "
        "with dilute unit-input turnover 1/T. Assume cleavage 1/T at "
        "1 U enzyme and 0.1 U/T condensation at unit inputs. No measured "
        "equilibrium in U. R-HSA-6787329, PMID 17804405 recombinant "
        "human PGM2 accepts deoxyribose 1-P (20.8 micromol/min/mg, "
        "Q96G03). Assume l05_pgm2 common 1 U binding scale for all "
        "six competing ligands on Mg-loaded enzyme. No conversion "
        "from specific activity or hepatocyte totals to active sites."
    )
    mutase: Stock = reads_amount(U)
    lyase: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    r1: Stock = reads_amount(U)
    r5: Stock = reads_amount(U)
    g1: Stock = reads_amount(U)
    g6: Stock = reads_amount(U)
    to_r5: Flow = reads_flow(U / T)
    to_r1: Flow = reads_flow(U / T)
    to_g6: Flow = reads_flow(U / T)
    to_g1: Flow = reads_flow(U / T)
    triose: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    shift = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    condensation = parameter(0.1 / (U * U * T), nonnegative=True)
    # Vary TYMP delivery and compare R5P reaching PRPS. Preserve
    # both directions of each pair with the same occupancy divisor.
    _base = 1 * U + r1 + r5 + g1 + g6
    _load = _base + one + five
    pentose = control(target=to_r5, replace=to_r5.baseline * _base / _load)
    salvage = control(target=to_r1, replace=to_r1.baseline * _base / _load)
    hexose = control(target=to_g6, replace=to_g6.baseline * _base / _load)
    back = control(target=to_g1, replace=to_g1.baseline * _base / _load)
    supply = flow(source=one, target=five, rate=shift * mutase * one * (1 * U) / _load)
    restore = flow(source=five, target=one, rate=0.1 * shift * mutase * five * (1 * U) / _load)
    split = cycle(
        rate=cleavage * lyase * five,
        per_cycle=[move(1, five, triose), form(1, aldehyde)], publish_extent=True,
    )
    condense = cycle(
        rate=condensation * lyase * triose * aldehyde,
        per_cycle=[move(1, triose, five), spend(1, aldehyde)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_dera", U)
five = cell.stock(cytosol, "deoxyribose_5_phosphate", U)
aldehyde = cell.stock(cytosol, "acetaldehyde", U)
route = DeoxypentoseCleavage(
    mutase=pgm2, lyase=active, one=sugar, five=five, triose=gap, aldehyde=aldehyde,
    r1=ribose, r5=r5p, g1=g1p, g6=g6p, to_r5=partition.pentose, to_r1=partition.salvage,
    to_g6=partition.hexose, to_g1=partition.back,
)
parts: tuple[Component, ...] = (
    route, Access(pool=five).named("deoxyribose_5p_access"),
    synthesis(active, 0.05 * U / T, source="Assume steady supply at 1 U active sites."),
    degradation(active, 0.05 / T, source="Borrow PGM2 lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, five: 0 * U, aldehyde: 0 * U}
