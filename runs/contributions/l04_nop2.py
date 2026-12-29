"""R-HSA-6790944. Human NOP2 work (PMC9561284) distinguishes
28S m5C4447 deposition from noncatalytic box C/D snoRNP association.
Use the existing U8-eligible large RNA pulse. Model early NOP2
residence as a competing route before U8 recruitment, with direct
docking in l06_nop58_u8 retained. Order is assumed. After capture,
both marked and unmarked substrates can acquire U8 and meet DDX51.
Each such particle contains one large RNA and one NOP2 until docking.
One SAM per methylated cytidine. The mark is left implicit after
handoff. No absolute rate from hepatocyte hours (PMID 29449567).
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_ddx51 as late, l06_nop58_u8 as early, l07_kmt2a as donor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class LargeRNAResidence(Component):
    source = (
        "Assume 1 T capture at unit partners, one transfer per T at "
        "4 U SAM as for WBSCR22. Use basal U8 docking for both states."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    u8: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(0.25 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * active * substrate,
                 per_cycle=[move(1, substrate, bound), spend(1, active)])
    methylate = cycle(rate=transfer * bound * sam,
                      per_cycle=[move(1, bound, marked), move(1, sam, sah)], publish_extent=True)
    dock = cycle(rate=capture * bound * u8,
                 per_cycle=[move(1, bound, complexed), spend(1, u8), form(1, active)])
    dock_marked = cycle(rate=capture * marked * u8,
                        per_cycle=[move(1, marked, complexed), spend(1, u8), form(1, active)])


active = cell.stock(nucleus, "active_nop2", U)
bound = cell.stock(nucleus, "nop2_pre28s_c4447", U)
marked = cell.stock(nucleus, "nop2_pre28s_m5c4447", U)
parts: tuple[Component, ...] = (
    Access(pool=active).named("free_nop2_access"),
    Access(pool=bound).named("nop2_c4447_access"),
    Access(pool=early.substrate).named("pre_u8_access"),
    Access(pool=late.u8).named("free_u8_access"),
    LargeRNAResidence(active=active, substrate=early.substrate, bound=bound, marked=marked,
                      sam=donor.sam, sah=donor.sah, u8=late.u8, complexed=late.occupied),
    synthesis(active, 0.1 * U / T, source="Assume unit free NOP2 steady supply."),
    degradation(active, 0.1 / T, source="Borrow 10 T DDX51 lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, bound: 0 * U, marked: 0 * U}
