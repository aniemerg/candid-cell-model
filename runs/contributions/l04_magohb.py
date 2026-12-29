"""Q96A72 and PMCID PMC3817150 support MAGOHB inclusion in EJC
cores. Represent reversible MAGOHB:RBM8A association in the nucleus
before an effective deposition and export delay. Use CWC22-bearing
occupancy as a permissive signal only. Neither spliceosome equivalents
nor RNA are withdrawn. EIF4A3 availability is implicit. Feed the same
reader pool already recycled by translation and PYM1. No second EJC
engagement is assigned to an individual junction.

Compare 0 and 1 U free MAGOHB at matched Y14 and CWC22 occupancy
for ACTB versus ALDH2 reader engagement and POLDIP3 redistribution.
Count one of each subunit per nuclear pair and each reader, including
residual and PYM-bound states. Do not transfer hepatocyte counts to U.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l04_early_activation as activation, l04_ejc as ejc
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class ReaderArrival(Component):
    source = "Assume 1 T minimum transfer delay, half recruitment at 0.1 U CWC22 marker."
    pair: Stock = reads_amount(U)
    marker: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    transfer = parameter(1 / T, nonnegative=True)
    deliver = flow(source=pair, target=available, rate=transfer * pair * marker / (marker + 0.1 * U),
                   publish_total=True)


magohb = cell.stock(nucleus, "available_magohb", U)
y14 = cell.stock(nucleus, "available_rbm8a", U)
pair = cell.stock(nucleus, "nuclear_magohb_rbm8a", U)
parts: tuple[Component, ...] = (
    CapPartner(cap=magohb, partner=y14, occupied=pair).named("magohb_y14_pair"),
    Access(pool=pair).named("magohb_y14_access"),
    ReaderArrival(pair=pair, marker=activation.act_i, available=ejc.free),
)
start: dict[Stock, Quantity] = {magohb: 0 * U, y14: 0 * U, pair: 0 * U}
