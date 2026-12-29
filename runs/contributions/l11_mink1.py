"""Transiently protect SMAD2 from the first TGFBR1 tail phosphorylation.

At fixed active receptor, count pT324 with all other SMAD2 forms and
compare SMAD4 capture and RBPMS-dependent nuclear entry. Each pT324
uses one ATP independently of the two C-terminal transfers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l10_tgfbr1 import smad2
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SmadExclusion(Component):
    source = (
        "Q8N4C8, PMC5413330 direct SMAD2 T324 phosphorylation and reduced "
        "C-terminal activation in mouse T cells. Transfer to an optional "
        "human signaling pulse. Approximate inhibition as exclusion of "
        "modified substrate. Borrow TGFBR1 transfer and access scales, "
        "assume 2 T mean persistence with buffered phosphatase and water."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)
    inhibit = cycle(rate=activity * kinase * substrate * atp,
                    per_cycle=[move(1, substrate, blocked), move(1, atp, adp)], publish_extent=True)
    restore = cycle(rate=removal * blocked, per_cycle=[move(1, blocked, substrate), form(1, pi)])


active = cell.stock(cytosol, "active_mink1", U)
blocked = cell.stock(cytosol, "smad2_pt324", U)
parts: tuple[Component, ...] = (
    SmadExclusion(kinase=active, substrate=smad2, blocked=blocked, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional active MINK1 pulse."),
    degradation(active, 0.25 / T, source="Assume 4 T mean activity as for TGFBR1."),
)
start: dict[Stock, Quantity] = {active: 0 * U, blocked: 0 * U}
