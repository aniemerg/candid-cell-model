"""Q9Y2T5, doi:10.1038/s41586-020-2019-0. Human GPR52
self-activation structure with mini-Gs supports ligand-free coupling.
Transfer to an optional surface cohort with full shared Gs. Assume
one heterotrimer per receptor, rapid GDP departure on association,
and forward exchange during a GTP-rich pulse. No inferred ligand.

At equal heterotrimer supply compare beta-adrenergic access and
adenylyl cyclase input across GPR52 amounts. Bound holds receptor,
alpha and beta-gamma but no guanine. GTP loading frees receptor and
beta-gamma. Existing hydrolysis and reassembly close the cycle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_gnao1 import partner
from runs.contributions.l12_adrb2 import trimer, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SelfActivation(Component):
    source = __doc__
    receptor: Stock = reads_amount(U)
    gs: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    # Split the GPR161 1 T reference exchange into two equal waits
    # at unit partners. Turnover competes only for free receptors.
    limit = parameter(3 / T, nonnegative=True)
    access = share(receptor, capacity=limit * receptor, grant=proportional)
    bind = parameter(2 / (U * T), nonnegative=True)
    load = parameter(2 / (U * T), nonnegative=True)
    couple = cycle(rate=bind * receptor * gs,
                   per_cycle=[move(1, receptor, bound), spend(1, gs), form(1, released)])
    activate = cycle(rate=load * donor * bound, publish_extent=True,
                     per_cycle=[move(1, bound, receptor), spend(1, donor),
                                form(1, alpha), form(1, pair)])


receptor = cell.stock(cytosol, "surface_gpr52", U)
bound = cell.stock(cytosol, "gpr52_nucleotide_free_gs", U)
parts: tuple[Component, ...] = (
    SelfActivation(receptor=receptor, gs=trimer, bound=bound, alpha=active,
                   pair=partner, donor=gtp, released=gdp),
    synthesis(receptor, 0 * U / T, source="Optional neuronal surface delivery."),
    degradation(receptor, 0.05 / T, source="Assume effective surface lifetime 20 exchange intervals."),
)
start: dict[Stock, Quantity] = {receptor: 0 * U, bound: 0 * U}
