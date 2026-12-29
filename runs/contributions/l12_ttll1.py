"""Reactome 99 R-HSA-8955869, human O95922, PMID 34782749.
Count active TTLL1 complex, including required partners. Model only
alpha tails on the pre-existing lattice cohort tracked for beta tails
in l08_ttll7. Assume initiation for this pulse, without inferring a
chain length distribution. No extra dimers or elongation here.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_ccp5 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlphaBranch(Component):
    source = (
        "Borrow TTLL7 ligation and CCP5 branch hydrolysis rates at unit "
        "inputs. Assume comparable accessibility of alpha and beta for "
        "CCP5 under dilute conditions. Each net branch stores one Glu. "
        "Only forward events cost ATP, with protons and water buffered."
    )
    writer: Stock = reads_amount(U)
    eraser: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    branch: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ligation = parameter(1 / (U * U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    add = cycle(rate=ligation * writer * tail * glu * atp,
                per_cycle=[move(1, tail, branch), spend(1, glu), move(1, atp, adp), form(1, pi)],
                publish_extent=True)
    remove = cycle(rate=hydrolysis * eraser * branch,
                   per_cycle=[move(1, branch, tail), form(1, glu)], publish_extent=True)


enzyme = cell.stock(cytosol, "active_ttll1_complex", U)
bare = cell.stock(cytosol, "alpha_tubulin_acceptor", U)
marked = cell.stock(cytosol, "alpha_tubulin_branch_glu", U)
reaction = AlphaBranch(writer=enzyme, eraser=active, tail=bare, branch=marked,
                       glu=glutamate, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(enzyme, 0.05 * U / T, source="Assume complex supply balances 1 U."),
    degradation(enzyme, 0.05 / T, source="Borrow TTLL7 20 T lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, bare: 0.25 * U, marked: 0 * U}
