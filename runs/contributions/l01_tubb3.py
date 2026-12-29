"""A neuronal TUBB3 contact competes with tau for lattice access.

Q13509, PMC5469302 reports UNC5C association with polymerized TUBB3
and netrin-1-induced uncoupling in neuronal cultures. Use the shared
bare lattice in a TUBB3-containing scenario. Assume spatial exclusion
of MAPs over one local footprint, without removing a tubulin dimer.
Vary netrin at fixed UNC5C and compare tau loading and DSCAM occupancy.
Track the receptor across three states, one lattice site per attached
receptor and one ligand per occupied receptor of either family.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_dscam import ligand
from runs.contributions.l07_mark1 import bare
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Unc5cCoupling(Component):
    source = (
        "Assume rapid netrin-driven displacement into the same "
        "liganded state as direct capture and no recapture until "
        "ligand departure. Borrow DSCAM 1 T unit encounter, 2 T "
        "residence and lattice-scale 2/T access. Ignore receptor "
        "internalization during the short pulse."
    )
    receptor: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    attach = cycle(rate=bind * receptor * track,
                   per_cycle=[move(1, receptor, attached), spend(1, track)])
    detach = cycle(rate=off * attached,
                   per_cycle=[move(1, attached, receptor), form(1, track)])
    capture = cycle(rate=bind * receptor * ligand,
                    per_cycle=[move(1, receptor, occupied), spend(1, ligand)])
    displace = cycle(rate=bind * attached * ligand,
                     per_cycle=[move(1, attached, occupied), spend(1, ligand), form(1, track)],
                     publish_extent=True)
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, receptor), form(1, ligand)])


receptor, attached, occupied = (cell.stock(cytosol, name, U) for name in
                                ("surface_unc5c", "unc5c_tubb3_lattice", "unc5c_ntn1"))
parts: tuple[Component, ...] = (
    Unc5cCoupling(receptor=receptor, track=bare, attached=attached, ligand=ligand, occupied=occupied),
    Access(pool=receptor).named("unc5c_access"),
    Access(pool=attached).named("unc5c_tubb3_access"),
    Access(pool=ligand).named("ntn1_access"),
)
start: dict[Stock, Quantity] = {receptor: 0 * U, attached: 0 * U, occupied: 0 * U}
