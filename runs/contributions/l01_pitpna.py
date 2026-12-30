"""Add ER lipid cohorts to compare PI delivery at increasing PC input.

The carrier total is free + PI-loaded + PC-loaded. Track PC arrivals in
Golgi PC and its products, PI arrivals in the three l09_pi3p patch states.
Net delivery assumes dilute acceptor membranes, no implied active pumping.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_pi3p import pi
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_osbp import pc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LipidPocket(Component):
    source = (
        "Q00169 GO:0008526 and GO:0120019. PMC138965 summarizes single "
        "lipid occupancy and 16-fold affinity preference for PI over PC. "
        "Assume equal microscopic release and encode preference in relative "
        "capture. Unit PI gives capture hazard 1/T. Both arrivals take "
        "1 T on average. ER-to-initiation-patch PI and ER-to-Golgi PC "
        "routing are hypotheses, with no targeting mechanism resolved."
    )
    free: Stock = reads_amount(U)
    donor_pi: Stock = reads_amount(U)
    donor_pc: Stock = reads_amount(U)
    bound_pi: Stock = reads_amount(U)
    bound_pc: Stock = reads_amount(U)
    target_pi: Stock = reads_amount(U)
    target_pc: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    pc_weight = parameter(0.0625, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    load_pi = cycle(rate=capture * free * donor_pi,
                    per_cycle=[spend(1, free), spend(1, donor_pi), form(1, bound_pi)])
    load_pc = cycle(rate=capture * pc_weight * free * donor_pc,
                    per_cycle=[spend(1, free), spend(1, donor_pc), form(1, bound_pc)])
    supply_pi = cycle(rate=release * bound_pi,
                      per_cycle=[spend(1, bound_pi), form(1, free), form(1, target_pi)], publish_extent=True)
    supply_pc = cycle(rate=release * bound_pc,
                      per_cycle=[spend(1, bound_pc), form(1, free), form(1, target_pc)], publish_extent=True)


free = cell.stock(cytosol, "pitpna_free", U)
bound_pi = cell.stock(cytosol, "pitpna_pi", U)
bound_pc = cell.stock(cytosol, "pitpna_pc", U)
er_pi = cell.stock(cytosol, "er_pi", U)
er_pc = cell.stock(cytosol, "er_pc", U)
transport = LipidPocket(free=free, donor_pi=er_pi, donor_pc=er_pc, bound_pi=bound_pi,
                        bound_pc=bound_pc, target_pi=pi, target_pc=pc)
# PITPNA loading here, SCP2 in l11_scp2, GPI initiation and the ER
# 4-kinase of l10b_er_pi4p all spend this pool, so it is split here,
# in its owner's file.
# The ER PC pool is spent just as widely -- PITPNA loading here, PEMT in
# l01_pemt, CEPT1 in l12_cept1, PTDSS1 in l08_ptdss1, TMEM68 in l12_tmem68,
# MTTP in l11_mttp and now apoB-100 lipidation in l08b_mttp_apob100 -- and
# had no policy at all, so it is split here too, with its declaration.
parts: tuple[Component, ...] = (transport, Access(pool=er_pi).named("er_pi_access"),
                                Access(pool=er_pc, ceiling=3 / T).named("er_pc_access"))
# Assume a stable half-unit carrier cohort during redistribution.
start: dict[Stock, Quantity] = {free: 0.5 * U, bound_pi: 0 * U, bound_pc: 0 * U, er_pi: 0 * U, er_pc: 0 * U}
