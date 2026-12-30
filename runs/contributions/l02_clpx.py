"""O76031. Conditional matrix ALAS2 maturation in erythroid cells.

PMID 28874591 discusses both PLP acquisition and ALAS turnover.
Model the acquisition branch. l03_alas2 retains holoenzyme turnover.
Count one PLP per apo site in a preformed dimer. Supply available
matrix PLP separately from cytosolic PNPO product. No assignment
of a transport mechanism. No hepatocyte hours mapped to T.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l03_alas2 import active as holo
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlasLoading(Component):
    source = (
        "Assume one CLPX ring per remodeling site. Allow slow spontaneous "
        "loading at 0.1/(U T). Assume 1 T capture and 1 T assisted "
        "loading at unit partners, one ATP budget unit per productive "
        "remodeling. Coupling unresolved. Water and H+ buffered."
    )
    ring: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    plp: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ring, capacity=limit * ring, grant=proportional)
    basal = parameter(0.1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assisted = parameter(1 / (U * U * T), nonnegative=True)
    slow = cycle(rate=basal * apo * plp,
                 per_cycle=[move(1, apo, holo), spend(1, plp)], publish_extent=True)
    bind = cycle(rate=capture * ring * apo, per_cycle=[move(1, apo, held), spend(1, ring)])
    retry = cycle(rate=release * held, per_cycle=[move(1, held, apo), form(1, ring)])
    load = cycle(rate=assisted * held * plp * atp,
                 per_cycle=[move(1, held, holo), form(1, ring), spend(1, plp),
                            move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(matrix, "active_clpx_ring", U)
apo = cell.stock(matrix, "apo_alas2_sites", U)
bound = cell.stock(matrix, "clpx_apo_alas2", U)
plp = cell.stock(matrix, "available_plp", U)
parts: tuple[Component, ...] = (
    AlasLoading(ring=active, apo=apo, held=bound, plp=plp, holo=holo,
                atp=atp_m, adp=adp_m, pi=phosphate),
    synthesis(active, 0.05 * U / T, source="Assume 1 U steady free rings."),
    degradation(active, 0.05 / T, source="Borrow BCS1L illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, apo: 0 * U, bound: 0 * U, plp: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=plp).named("bl_l02_clpx_plp_access"),
)
