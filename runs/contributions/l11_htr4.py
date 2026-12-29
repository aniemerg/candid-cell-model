"""Optional HTR4 on the same surface as HTR3A.

Supply free receptor alongside the HTR3A agonist and ADRB2 Gs pulse.
Compare HTR3A sodium entry and ADRB1 cyclase output with binding off.
Count occupied once and conducting and inactive HTR3A three times each
in the extracellular serotonin balance. MAOA sees a separate inside pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_htr3a import agonist
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_gnao1 import partner
from runs.contributions.l12_adrb2 import trimer, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Htr4Exchange(Component):
    source = (
        "R03 Q13639 410609. PDB 7XT8, Huang et al. Mol Cell 2022, "
        "5-HT4-Gs structure. Select the Gs branch in a compatible cell, "
        "leaving Gi coupling unresolved. Assume one agonist, stable "
        "receptors, 1 T binding time at HTR3A's reference 3 U agonist "
        "and 2 T residence. Borrow ADRB2 exchange and assume access "
        "capacity three times the reference opening hazard."
    )
    ligand: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    gs: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    binding = parameter((1 / 3) / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(ligand, capacity=ceiling * ligand, grant=proportional)
    bind = cycle(rate=binding * free * ligand,
                 per_cycle=[move(1, free, bound), spend(1, ligand)])
    dissociate = cycle(rate=release * bound,
                       per_cycle=[move(1, bound, free), form(1, ligand)])
    activate = cycle(rate=exchange * bound * gs * gtp,
                     per_cycle=[move(1, gs, alpha), form(1, partner), move(1, gtp, gdp)],
                     publish_extent=True)


free = cell.stock(cytosol, "surface_htr4", U)
occupied = cell.stock(cytosol, "serotonin_htr4", U)
route = Htr4Exchange(ligand=agonist, free=free, bound=occupied, gs=trimer,
                     alpha=active, partner=partner, gtp=gtp, gdp=gdp)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {free: 0 * U, occupied: 0 * U}
