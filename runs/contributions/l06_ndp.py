"""Conditional retinal endothelial surface pulse. Norrin capture draws
FZD4 away from DVL3 sorting and leaves less LRP6 for DKK1. Include
two FZD4 and one Norrin dimer per priming extent after pooling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dkk1 import receptor
from runs.contributions.l06_cdk14 import primed
from runs.contributions.l06_wnt1 import WntOnePriming
from runs.contributions.l09_fbxo17 import client
from runs.contributions.l09_pdzrn3 import surface
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NorrinCapture(Component):
    source = (
        "PMID 24186977 Norrin dimer, FZD4 and LRP5/6 extracellular "
        "binding. Approximate preassociated FZD4 pairs by rapid equilibrium "
        "with free receptors. Assume productive TSPAN12 context and overlap "
        "with the unoccupied endothelial PDZRN3 cohort. Use unit-input "
        "capture 1 U/T and 0.5/T release as in WNT1."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * ligand * receptor * receptor,
                 per_cycle=[move(1, ligand, occupied), spend(2, receptor)])
    release = cycle(rate=off * occupied, per_cycle=[move(1, occupied, ligand), form(2, receptor)])


class NorrinPriming(WntOnePriming):
    source = (
        "PMID 24186977. Count the first productive LRP6 per occupied "
        "pair. Assume WNT1-like GSK3B priming and subsequent CK1 access. "
        "Borrow 1/(U T) association, 0.5/T off and 1/(U^2 T) priming."
    )


dimer, pair, ternary = (
    cell.stock(cytosol, name, U) for name in (
        "extracellular_norrin_dimers", "norrin_fzd4_pair", "norrin_fzd4_lrp6",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=surface).named("endothelial_fzd4_access"),
    Access(pool=pair).named("norrin_fzd4_access"),
    Access(pool=ternary).named("norrin_lrp6_access"),
    NorrinCapture(ligand=dimer, receptor=surface, occupied=pair),
    NorrinPriming(ligand=pair, receptor=receptor, engaged=ternary,
                  kinase=client, product=primed, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (dimer, pair, ternary)}
