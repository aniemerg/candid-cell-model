"""Add a preloaded plasma-membrane RAP2B pulse at fixed PLCE1.
Isolate this branch with AVIL input off to avoid assigning the same
EGFR response twice. Bound enzyme leaves the implicit cortical route.
Count one guanine nucleotide per RAP2B and one IP3 per DAG released.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_avil import enzyme
from runs.contributions.l05_bdkrb2 import dag, ip3, pip2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Rap2bPlc(Component):
    source = (
        "P61225 RHEA:19669 and PMID 15143162 HEK293 EGF response, "
        "RAP2B binding and membrane recruitment of PLC epsilon. Start "
        "after exchange, omit recycling and assume 1:1 capture with "
        "1 T unit-input association, 2 T residence and 10 T effective "
        "GTP lifetime including unresolved GAPs in both forms. Borrow "
        "l01_avil PIP2 kinetics. Buffer water and protons."
    )
    loaded: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    plc: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U*T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hydrolysis = parameter(0.1 / T, nonnegative=True)
    activity = parameter(1 / (U*T), nonnegative=True)
    dock = cycle(rate=binding * loaded * plc, per_cycle=[move(1, loaded, complexed), spend(1, plc)])
    leave = cycle(rate=release * complexed, per_cycle=[move(1, complexed, loaded), form(1, plc)])
    reset = cycle(rate=hydrolysis * loaded, per_cycle=[move(1, loaded, resting), form(1, pi)])
    terminate = cycle(rate=hydrolysis * complexed,
                      per_cycle=[move(1, complexed, resting), form(1, plc), form(1, pi)])
    split = cycle(rate=activity * complexed * substrate,
                  per_cycle=[move(1, substrate, lipid), form(1, soluble)], publish_extent=True)


loaded, resting, bound = (cell.stock(cytosol, "surface_rap2b_" + name, U)
                          for name in ("gtp", "gdp", "gtp_plce1"))
parts: tuple[Component, ...] = (
    Access(pool=enzyme).named("plce1_access"),
    Access(pool=loaded).named("rap2b_access"),
    Access(pool=bound).named("rap2b_plce1_access"),
    Rap2bPlc(loaded=loaded, resting=resting, plc=enzyme, complexed=bound,
             substrate=pip2, lipid=dag, soluble=ip3, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (loaded, resting, bound)}
