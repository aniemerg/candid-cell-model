"""Divert available Tyr exon pairs into the Archease-loaded route.
Loaded ligase is shared with Leu exons. Account for one GMP across
enzyme, phosphodiester intermediate and free GMP. Use existing nuclear
activation and Tyr export without a second GTP or PPi entry.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_archease import loaded
from runs.contributions.l07_rtcb import active, pairs, joined, gmp
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class ExonActivation(Component):
    source = (
        "Q9Y3I0 RHEA:68088 and PMID 38493148. Assume accessible Tyr "
        "pairs enter with a cyclic phosphate and a 5-prime hydroxyl. "
        "Resolve ring opening, transfer to the resulting 3-prime phosphate "
        "and attack by the paired hydroxyl. Retain deguanylated RTCB "
        "until sealing. Borrow l05_archease 2/(U T) recruitment, assume "
        "0.25 T for each subsequent chemical step. Water buffered."
    )
    ligase_gmp: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    transfer = parameter(4 / T, nonnegative=True)
    sealing = parameter(4 / T, nonnegative=True)
    open_pair = cycle(rate=association * ligase_gmp * substrate,
                      per_cycle=[move(1, substrate, opened), spend(1, ligase_gmp)])
    guanylate = cycle(rate=transfer * opened, per_cycle=[move(1, opened, activated)], publish_extent=True)
    seal = cycle(rate=sealing * activated,
                 per_cycle=[move(1, activated, product), form(1, ligase), form(1, released)], publish_extent=True)


opened = cell.stock(nucleus, "rtcb_gmp_tyr_exons_3p", U)
activated = cell.stock(nucleus, "rtcb_tyr_exons_3ppg", U)
parts: tuple[Component, ...] = (
    Access(pool=loaded).named("rtcb_gmp_access"),
    ExonActivation(ligase_gmp=loaded, substrate=pairs, opened=opened, activated=activated,
                   ligase=active, product=joined, released=gmp),
)
start: dict[Stock, Quantity] = {opened: 0 * U, activated: 0 * U}
