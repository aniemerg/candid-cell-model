"""Compare EPN3 coat return with and without neuronal DNM1.

Count detached vesicles with EPN3, lipid and clathrin until DNAJC6
recruits HSPA8. Follow free endophilin and AP1B clathrin availability.
One effective GTP cycle precedes a separate HSPA8 ATP cycle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_lamp2a import hspa8
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_auxilin import auxilin, bound
from runs.contributions.l11_sh3gl3 import occupied, pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NeuronalScission(Component):
    source = (
        "Q05193 RHEA:19669. Nat Cell Biol 1:119 (1999) supports dynamin-dependent "
        "coated vesicle formation in permeabilized cells. Extrapolate "
        "endophilin involvement to the mixed SH3GL3 pair on a neuronal "
        "patch. Assume one effective DNM1 team and one representative "
        "GTP per coat equivalent, independent of podocyte dynamin. "
        "Match EPN3 unit encounter, l11_auxilin ATP capture and two "
        "pools/T access. Buffered water, immediate endophilin release."
    )
    team: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    vesicle: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    complex: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pit, capacity=limit * pit, grant=proportional)
    factor_access = share(factor, capacity=limit * factor, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    recruitment = parameter(2 / (U * U * U * T), nonnegative=True)
    detach = cycle(rate=activity * team * pit * donor,
                   per_cycle=[move(1, pit, vesicle), form(1, released), move(1, donor, spent), form(1, pi)],
                   publish_extent=True)
    capture = cycle(rate=recruitment * vesicle * factor * chaperone * atp,
                    per_cycle=[move(1, vesicle, complex), spend(1, factor), spend(1, chaperone), spend(1, atp)],
                    publish_extent=True)


active = cell.stock(cytosol, "active_dnm1_teams", U)
detached = cell.stock(cytosol, "dnm1_released_epn3_coat", U)
route = NeuronalScission(team=active, pit=occupied, released=pair, vesicle=detached, donor=gtp, spent=gdp,
                         pi=phosphate_c, factor=auxilin, chaperone=hspa8, atp=atp_c, complex=bound)
supply = synthesis(active, 0 * U / T, source="Optional neuronal scission machinery.")
loss = degradation(active, 0.05 / T, source="Borrow DNAJC6 20 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, detached: 0 * U}
