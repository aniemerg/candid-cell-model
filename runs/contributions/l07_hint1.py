"""An optional cytosolic AMP-NH2 cohort supplies the common AMP signal.

P49773 RHEA:67916, PMID 17217311. Follow hydrolysis of adenosine
5'-phosphoramidate only. The reported 0.04 and 0.13 µM Km values
(PMID 17337452, 23614568) concern indolepropionic acyl-adenylate
and tryptamine adenosine phosphoramidate respectively. Neither is
a constant for this substrate. Buffer water and acid-base exchange.

The endogenous input rate is unknown. Compare equal finite pulses
with and without cytosolic HINT1. Each substrate lost supplies one
AMP to l09_raptor's AMPK response and one ammonium to l12_upb1's
pool. Count adenosine across substrate and AMP, with no ATP debit
or claim about the source of this substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Phosphoramidase(Component):
    source = "P49773. Count active site equivalents. Assume half response at 1 U and 1/T turnover."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolysis = cycle(
        rate=turnover * enzyme * (substrate / (1 * U + substrate)),
        per_cycle=[move(1, substrate, nucleotide), form(1, nitrogen)], publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_hint1", U)
substrate = cell.stock(cytosol, "adenosine_phosphoramidate", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0.1 * U / T, source="Assume cytosolic supply including assembly at 1 U."),
    degradation(enzyme, 0.1 / T, source="Assume ten catalytic times per active lifetime."),
    Phosphoramidase(enzyme=enzyme, substrate=substrate, nucleotide=amp, nitrogen=ammonium),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, substrate: 0 * U}
