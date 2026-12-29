"""Q15257 nuclear cohort, PMID 24100351 structural and activity data.

PTPA stabilizes apo PP2A and enables ATP-dependent metal loading.
Follow a finite latent catalytic subunit cohort with one reserved
scaffold each. Release active A/C cores to B56, PR70 and LCMT1.
Basal core supply stays in l09_b56a. No independent assignment of
an isomerization step. Assume rapid nuclear nucleotide exchange.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l09_b56a import core
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Pp2aActivation(Component):
    source = (
        "Assume one PTPA per apo site, 1 T loading at unit partners "
        "and 2 T dissociation. Budget one ATP per completion with "
        "1/T hazard at unit ATP. Metals available, water buffered."
    )
    free: Stock = reads_amount(U)
    latent: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    capture = cycle(rate=encounter * free * latent,
                    per_cycle=[move(1, latent, occupied), spend(1, free)])
    detach = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, latent), form(1, free)])
    activate = cycle(rate=turnover * occupied * atp,
                     per_cycle=[move(1, occupied, active), form(1, free),
                                move(1, atp, adp), form(1, pi)], publish_extent=True)


free = cell.stock(nucleus, "active_ptpa", U)
latent = cell.stock(nucleus, "apo_pp2a_scaffold_sets", U)
bound = cell.stock(nucleus, "ptpa_apo_pp2a_sets", U)
parts: tuple[Component, ...] = (
    Pp2aActivation(free=free, latent=latent, occupied=bound, active=core,
                   atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(free, 0.05 * U / T, source="Assume balance at 0.5 U free as for B56."),
    degradation(free, 0.1 / T, source="Borrow B56 holoenzyme 10 T lifetime."),
)
start: dict[Stock, Quantity] = {free: 0.5 * U, latent: 0 * U, bound: 0 * U}
