"""Recruit a finite C2CD3 pulse upstream of distal appendage assembly.

Reactome R-HSA-5626220. PMID 24469809 Fig 1 reports microtubule- and
PCM1-dependent satellite localization in mammalian cells with residual
centriolar C2CD3 following satellite dispersal. Allow direct mother-site
capture and reversible satellite residence. Neither obligatory satellite
transit nor direct physical binding to PCM1 is established here.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, spend, share
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l12_c2cd3 import immature
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MotherRecruitment(Component):
    source = (
        "One PCM1-positive satellite slot or one distal site per C2CD3 "
        "equivalent. Assume rapid track contact with 1 U polymer half "
        "effect. Match the 1 T assembly timescale of l12_c2cd3 for both "
        "encounters at unit inputs and satellite residence. Mother sites "
        "remain occupied through docking. Only the added cohort is counted."
    )
    free: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    satellite: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    mother: Stock = reads_amount(U)
    seeded: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    retain = cycle(rate=association * free * slots * tracks / (tracks + 1 * U),
                   per_cycle=[move(1, free, satellite), spend(1, slots)])
    release = cycle(rate=dissociation * satellite,
                    per_cycle=[move(1, satellite, free), form(1, slots)])
    seed = cycle(rate=docking * free * mother,
                 per_cycle=[move(1, mother, seeded), spend(1, free)], publish_extent=True)


free = cell.stock(cytosol, "available_c2cd3", U)
slots = cell.stock(cytosol, "pcm1_satellite_sites", U)
satellite = cell.stock(cytosol, "satellite_c2cd3", U)
mother = cell.stock(cytosol, "vacant_mother_distal_sites", U)
route = MotherRecruitment(free=free, slots=slots, satellite=satellite, tracks=polymer,
                          mother=mother, seeded=immature)
parts: tuple[Component, ...] = (route,)
# Compare CEP83 occupancy with or without satellite slots at equal polymer.
# Slots + satellite and free + satellite + cumulative seed are fixed.
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, slots, satellite, mother)}
