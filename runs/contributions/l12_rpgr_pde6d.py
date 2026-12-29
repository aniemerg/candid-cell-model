"""CPX-26796, PMID 23559067 and PMC6078598. Use the proposed
transition-zone docking role of the RPGR RCC1-like region with
cargo-loaded PDE6D. Assume free local RPGR positions compete with
RPGRIP1 anchoring. Model delivery to the ciliary membrane across
the diffusion barrier, without transbilayer transport.

At fixed carrier compare PI4P and TULP3 occupancy as RPGR varies.
Add one INPP5E, carrier and RPGR per dock. ARL3 displacement returns
RPGR and joins the existing ARL3-GTP carrier recycling route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pde6d import loaded, switch, active, recycling, cilium
from runs.contributions.l01_rpgrip1 import free
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class CarrierDock(Component):
    source = (
        "Borrow RPGR capture 1/(U T) and 2 T residence. Assume "
        "twofold higher effective ARL3 access at the transition "
        "zone versus undocked cargo. No measured affinity implied."
    )
    receptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    dock: Stock = reads_amount(U)
    arl: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    unload = parameter(2 / (U * T), nonnegative=True)
    capture = cycle(rate=on * receptor * cargo,
                    per_cycle=[move(1, cargo, dock), spend(1, receptor)])
    escape = cycle(rate=off * dock, per_cycle=[move(1, dock, cargo), form(1, receptor)])
    deliver = cycle(rate=unload * dock * arl,
                    per_cycle=[move(1, dock, enzyme), move(1, arl, returning), form(1, receptor)],
                    publish_extent=True)


dock = cell.stock(cilium, "rpgr_pde6d_inpp5e", U)
parts: tuple[Component, ...] = (
    Access(pool=loaded).named("pde6d_inpp5e_access"),
    Access(pool=free).named("rpgr_position_access"),
    Access(pool=dock).named("rpgr_pde6d_access"),
    CarrierDock(receptor=free, cargo=loaded, dock=dock, arl=switch, enzyme=active, returning=recycling),
)
start: dict[Stock, Quantity] = {dock: 0 * U}
