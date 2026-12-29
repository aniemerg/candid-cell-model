"""Nuclear SCP2 supplies SMAD1 to the common RANBP3L export pool.

O14595 RHEA:20629. PMID 16882717 identifies human SCP2 as a SMAD1
C-terminal phosphatase in BMP signaling. Retain the 2:1 activated
SMAD1:SMAD4 composition of l07_smad. Assume a CBP-free trimer can
sample an exposed tail. Lump both hydrolyses on one SMAD1, trimer
breakup and return of the still-marked partners into one reset. Retain
the reset chain for RANBP3L export. No effect on linker sites or SMAD2 modeled.

Compare matched BMP input with differing nuclear SCP2. Each reset
preempts one CBP recruitment opportunity and restores one substrate
for subsequent export. Count one SMAD4 and two SMAD1 per trimer.
Release exactly the two phosphates charged to the reset subunit by
the existing activation step. Buffer water and exchange Pi rapidly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_ranbp3l import cargo
from runs.contributions.l07_smad import heterotrimer, smad1_p, smad4
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class SmadReset(Component):
    source = "PMID 16882717. Assume 2 T effective reset at unit enzyme, matching trimer residence."
    enzyme: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=activity * enzyme * mixed,
        per_cycle=[spend(1, mixed), form(1, reset), form(1, remaining), form(1, partner), form(2, pi)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_ctdsp2", U)
parts: tuple[Component, ...] = (
    synthesis(active, 0.1 * U / T, source="Assume nuclear supply at 1 U reference."),
    degradation(active, 0.1 / T, source="Borrow SSU72 mean active lifetime of 10 T."),
    SmadReset(enzyme=active, mixed=heterotrimer, reset=cargo, remaining=smad1_p,
              partner=smad4, pi=phosphate_c).named("ctdsp2_smadreset"),
)
start: dict[Stock, Quantity] = {active: 1 * U}
