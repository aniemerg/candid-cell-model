"""Connect the existing surface GLUT4 pulse to glycolytic commitment.

P14672 GO:0055056. In l08_trarg1, vary initial mobile GLUT4 with the
same extracellular glucose and TRARG1. Keep l10_sglt1 uptake and the
l10_agl branch pulse fixed. Compare net GLUT4 transfer, HK1 trapping,
PFKL ATP use and ALDOA cleavage. Products are pooled, so a difference
in throughput cannot establish which glucose molecules reached PFKL.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l10_agl import g6p
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_fbp2 import f6p, fbp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycolyticEntry(Component):
    source = (
        "Human GPI P06744 and PFKL P17858. Approximate reversible isomerization "
        "with an assumed isolated F6P:G6P equilibrium of 0.3, as in dual "
        "oscillator glycolysis models. Set reverse hazard to 1/T at 1 U GPI. "
        "PMC8802628 Fig S4, recombinant human PFKL, supports substrate and "
        "inhibitor roles for ATP. Assume half occupancy at 0.5 U ATP and "
        "half inhibition at 2 U. Buffer Mg and protons. Ignore sugar allostery. "
        "At unit ATP and PFKL the forward hazard is 4/9 per T, comparable to "
        "the opposing FBP2 scale. Their coexistence allows ATP-consuming cycling."
    )
    isomerase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    fructose: Stock = reads_amount(U)
    bisphosphate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    equilibrium = parameter(0.3, nonnegative=True)
    reverse = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    # Compete for G6P with the existing oxidative pentose branch.
    partition = share(glucose, capacity=ceiling * glucose, grant=proportional)
    access = share(fructose, capacity=ceiling * fructose, grant=proportional)
    forward = flow(source=glucose, target=fructose,
                   rate=reverse * equilibrium * isomerase * glucose, publish_total=True)
    backward = flow(source=fructose, target=glucose,
                    rate=reverse * isomerase * fructose, publish_total=True)
    commit = cycle(
        rate=activity * kinase * fructose * donor / (donor + 0.5 * U) / (1 + donor / (2 * U)),
        per_cycle=[move(1, fructose, bisphosphate), move(1, donor, spent)],
        publish_extent=True,
    )


gpi = cell.stock(cytosol, "active_glucose_phosphate_isomerase", U)
pfkl = cell.stock(cytosol, "active_pfkl", U)
entry = GlycolyticEntry(isomerase=gpi, kinase=pfkl, glucose=g6p, fructose=f6p,
                        bisphosphate=fbp, donor=atp_c, spent=adp_c)
parts: tuple[Component, ...] = (
    entry,
    *(part for enzyme in (gpi, pfkl) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume replacement at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Use l10_fbp2 synthetic 10 T mean lifetime."),
    )),
)
start: dict[Stock, Quantity] = {gpi: 1 * U, pfkl: 1 * U}
