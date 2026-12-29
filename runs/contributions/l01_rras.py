"""Compare PI3K capture by phosphorylated IRS1 and PIP3 output with
equal active RRAS pulses and different reset rates. Total RRAS includes
the occupied kinase. Hydrolysis keeps GDP on the switch and frees Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_tek import path, pip3
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_pdgfra import EffectorBinding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RasReset(Component):
    source = (
        "P10301 RHEA:19669, PMID 16773572. PMC416418 compares Ras "
        "family activation of PI3K isoforms. Treat the available class "
        "IA cohort as RRAS-responsive p85:p110delta for this pulse. "
        "Assume alternative localization to receptor-bound PI3K, matching "
        "PDGFRA recruitment and TEK lipid turnover. Approximate intrinsic "
        "plus GAP reset by one 2 T residence after effector release. "
        "Water buffered, single turnover with no RRAS replenishment."
    )
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    hydrolysis = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    reset = cycle(rate=hydrolysis * active,
                  per_cycle=[move(1, active, inactive), form(1, pi)], publish_extent=True)
    convert = cycle(rate=path.conversion * engaged * lipid * atp,
                    per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "membrane_rras_gtp", U)
inactive = cell.stock(cytosol, "membrane_rras_gdp", U)
bound = cell.stock(cytosol, "membrane_rras_gtp_pi3k", U)
parts: tuple[Component, ...] = (
    EffectorBinding(site=active, free=free, bound=bound).named("rras_pi3k"),
    RasReset(active=active, inactive=inactive, engaged=bound, pi=phosphate_c,
             atp=atp_c, adp=adp_c, lipid=pip2, product=pip3),
)
start: dict[Stock, Quantity] = {active: 0 * U, inactive: 0 * U, bound: 0 * U}
