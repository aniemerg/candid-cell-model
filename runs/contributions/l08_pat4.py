"""Q6YBV0 lysosome membrane scenario. Human PAT4 in Xenopus oocytes
(PMID 21097500) showed neutral, sodium-independent transport without
proton coupling. Transfer the packet 1.7 µM Trp and 3.1 µM Pro scales
to illustrative equal reference pools at 1 µM/U. These are affinity
proxies from surface assays, not measured lysosomal kinetics.

PAT4 shares lumen proline with proton-coupled PAT1. WARS1 and EPRS1
draw on the cytosolic products for charging. Include reverse flux and
track each amino acid separately across membranes. No pH extrapolation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_pat1 import lumen, free
from runs.contributions.l06_wars1 import trp
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PatFourTransport(Component):
    source = (
        "Assume mutually exclusive access on both sides with symmetric "
        "affinities, 1/T maximum turnover and no other substrates."
    )
    carrier: Stock = reads_amount(U)
    pl: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    wl: Stock = reads_amount(U)
    wc: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    kp = parameter(3.1 * U, within=(0.001, 1000))
    kw = parameter(1.7 * U, within=(0.001, 1000))
    _rate = turnover * carrier / (1 + (pl + pc) / kp + (wl + wc) / kw)
    give_trp = cycle(rate=_rate * wl / kw, per_cycle=[move(1, wl, wc)], publish_extent=True)
    take_trp = cycle(rate=_rate * wc / kw, per_cycle=[move(1, wc, wl)], publish_extent=True)
    give_pro = cycle(rate=_rate * pl / kp, per_cycle=[move(1, pl, pc)], publish_extent=True)
    take_pro = cycle(rate=_rate * pc / kp, per_cycle=[move(1, pc, pl)], publish_extent=True)


carrier = cell.stock(lysosome, "active_pat4", U)
local = cell.stock(lysosome, "tryptophan", U)
route = PatFourTransport(carrier=carrier, pl=lumen, pc=free, wl=local, wc=trp)
parts: tuple[Component, ...] = (
    route, Access(pool=lumen).named("lysosomal_pro_access"), Access(pool=free).named("cytosolic_pro_access"),
    synthesis(carrier, 0 * U / T, source="Optional lysosomal cohort only."),
    degradation(carrier, 0.05 / T, source="Borrow PAT1 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, local: 0 * U}
