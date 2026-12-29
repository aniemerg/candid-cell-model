"""Q96A72 and PMCID PMC3817150 support MAGOHB inclusion in EJC
cores. Represent reversible MAGOHB:RBM8A association in the nucleus
before an effective deposition and export delay. Use CWC22-bearing
occupancy as a permissive signal only. Neither spliceosome equivalents
nor RNA are withdrawn. PMID 25870412 supports CWC22 recruitment of EIF4A3.
Count EIF4A3 staged for assembly separately from CWC22 itself. Feed the same
reader pool already recycled by translation and PYM1. No second EJC
engagement is assigned to an individual junction.

Compare 0 and 1 U free MAGOHB at matched Y14 and CWC22 occupancy
for ACTB versus ALDH2 reader engagement and POLDIP3 redistribution.
Count one of each subunit per nuclear pair and each reader, including
residual and PYM-bound states. Count one EIF4A3 per new delivery
until entry to the existing implicit cytosolic recycling pool. No
return from that pool to new assembly during the pulse. Do not transfer hepatocyte counts to U.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions import l04_early_activation as activation, l04_ejc as ejc
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class ReaderArrival(Component):
    source = "Assume 1 T minimum transfer delay, half recruitment at 0.1 U CWC22 marker."
    pair: Stock = reads_amount(U)
    marker: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    staged: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    transfer = parameter(1 / T, nonnegative=True)
    # Rapid reversible recruitment followed by capture at the unit
    # encounter scale. Released EIF4A3 can sample a later spliceosome.
    association = parameter(1 / (U * T), nonnegative=True)
    recruit = flow(source=free, target=staged, rate=transfer * free * marker / (marker + 0.1 * U))
    release = flow(source=staged, target=free, rate=transfer * staged)
    deliver = cycle(rate=association * staged * pair,
                    per_cycle=[move(1, pair, available), spend(1, staged)], publish_extent=True)


magohb = cell.stock(nucleus, "available_magohb", U)
y14 = cell.stock(nucleus, "available_rbm8a", U)
pair = cell.stock(nucleus, "nuclear_magohb_rbm8a", U)
free = cell.stock(nucleus, "available_eif4a3", U)
staged = cell.stock(nucleus, "cwc22_recruited_eif4a3", U)
parts: tuple[Component, ...] = (
    CapPartner(cap=magohb, partner=y14, occupied=pair).named("magohb_y14_pair"),
    Access(pool=pair).named("magohb_y14_access"),
    Access(pool=staged).named("staged_eif4a3_access"),
    ReaderArrival(free=free, staged=staged, pair=pair, marker=activation.act_i, available=ejc.free),
)
start: dict[Stock, Quantity] = {free: 1 * U, staged: 0 * U, magohb: 0 * U, y14: 0 * U, pair: 0 * U}


class MagohDelivery(Component):
    source = (
        "CPX-1942, PMID 12781131. One MAGOH and one Y14. Assume "
        "the same reversible encounter and 1 T unit EIF4A3 capture "
        "as for MAGOHB. Compare paralog delivery extents at equal "
        "Y14. After delivery pool both as functional EJC equivalents "
        "through residual pair release. No paralog-specific decay."
    )
    pair: Stock = reads_amount(U)
    staged: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(rate=association * staged * pair,
                    per_cycle=[move(1, pair, available), spend(1, staged)], publish_extent=True)


magoh = cell.stock(nucleus, "available_magoh", U)
canonical = cell.stock(nucleus, "nuclear_magoh_rbm8a", U)
parts += (
    Access(pool=y14).named("rbm8a_paralog_access"),
    Access(pool=canonical).named("magoh_y14_access"),
    CapPartner(cap=magoh, partner=y14, occupied=canonical).named("magoh_y14_pair"),
    MagohDelivery(pair=canonical, staged=staged, available=ejc.free),
)
start.update({magoh: 0 * U, canonical: 0 * U})
