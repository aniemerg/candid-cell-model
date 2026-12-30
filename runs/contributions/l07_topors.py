"""TOPORS-dependent SUMO1 on the undocked SIN3A cohort.

R-HSA-4085994, PMID 17803295. Mammalian cell observations support
conjugation but do not determine its effect on promoter occupancy.
Assume accessible SIN3A within free FAM60A sets. Let both forms use
identical docking and HDAC rates. Resolve their occupancy separately.
Only free conjugates can return SUMO1 for reactivation via UBA2.
Free unmodified turnover remains with l07_sin3a.

With 1 U eligible slots compare zero and 0.5 U TOPORS. Follow tagged
occupancy and charged UBC9 remaining for PIAS4. Each tagged free or
retained complex counts one SIN3A and one SUMO1. Every tag returns
one discharged E2. Deconjugation returns mature SUMO1, never charged E2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sin3a import Sin3aErasure, Sin3aRetention, complex_free, eligible
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l09_pias4 import VhlSumoylation
from runs.contributions.l10_senp import senp1
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class ToporsTransfer(VhlSumoylation):
    source = "PMID 17803295. One tag per set, borrowing PIAS4 1/(U² T) transfer scale."


class Sin3aReset(Component):
    source = (
        "Assume SENP1 access to exposed SUMO1, with the generic "
        "l10_senp 1/(U T) scale and buffered water. Specificity unknown."
    )
    protease: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(rate=activity * protease * tagged,
                   per_cycle=[move(1, tagged, plain), form(1, sumo)], publish_extent=True)


active = cell.stock(nucleus, "sumo_competent_topors", U)
tagged = cell.stock(nucleus, "sumo1_sin3a_available", U)
bound = cell.stock(nucleus, "sumo1_sin3a_retained", U)
start: dict[Stock, Quantity] = {active: 0 * U, tagged: 0 * U, bound: 0 * U}
parts: tuple[Component, ...] = (
    ToporsTransfer(ligase=active, donor=charged, discharged=free, client=complex_free, modified=tagged),
    Sin3aReset(protease=senp1, tagged=tagged, plain=complex_free, sumo=released),
    Sin3aRetention(available=tagged, complex_site=eligible, recruited=bound).named("sumo_sin3a_dock"),
    Sin3aErasure(active=bound, marked=acetylated, vacant=unmarked).named("sumo_sin3a_erase"),
    RemodelerAccess(pool=eligible).named("sin3a_slot_access"),
    RemodelerAccess(pool=tagged).named("sumo_sin3a_access"),
    pt.synthesis(active, 0 * U / T, source="Optional SUMO-active TOPORS pulse."),
    pt.degradation(active, 0.1 / T, source="Borrow PIAS4 10 T effective lifetime."),
)

parts = (*parts, *shared_draws(active))
