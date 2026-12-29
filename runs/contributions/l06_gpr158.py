"""Compare a GNAO1 pulse with equal preassembled GPR158-RGS7-Gβ5 and
different glycine inputs. Bound ligand counts toward the GRIN1 bath balance.
Every extra reset restores GDP-bound alpha and liberates one phosphate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_grin1 import glycine
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_gnao1 import active, resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycineBrake(Component):
    source = (
        "Q5T848 rows 474070-71, PMID 36996198 Fig 2C-E: glycine slows "
        "Gαo deactivation with GPR158 and RGS7/Gβ5. Use the limiting case "
        "of no extra GAP activity from occupied units. Functional IC50 "
        "(~3 micromolar) is neither a binding constant nor calibrated in U. "
        "Assume 1 U half occupancy and 1 T residence, and match basal "
        "hydrolysis at 1 U unliganded assemblies. Allow both unit requests."
    )
    bath: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    gap = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(loaded, capacity=ceiling * loaded, grant=proportional)
    bind = cycle(rate=binding * ready * bath,
                 per_cycle=[move(1, ready, inhibited), spend(1, bath)])
    detach = cycle(rate=release * inhibited,
                   per_cycle=[move(1, inhibited, ready), form(1, bath)])
    hydrolyze = cycle(rate=gap * ready * loaded,
                      per_cycle=[move(1, loaded, reset), form(1, pi)], publish_extent=True)


free = cell.stock(cytosol, "gpr158_rgs7_gnb5", U)
bound = cell.stock(cytosol, "glycine_gpr158_rgs7_gnb5", U)
signal = GlycineBrake(bath=glycine, ready=free, inhibited=bound,
                      loaded=active, reset=resting, pi=phosphate_c)
supply = synthesis(free, 0 * U / T, source="Optional pulse of intact signaling assemblies.")
loss = degradation(free, 0.05 / T, source="Assume only unoccupied assemblies retire over 20 T.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (signal, supply, loss,
    SharedDraw(pool=free).named("cytosol_gpr158_rgs7_gnb5_shared_draw"))
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
