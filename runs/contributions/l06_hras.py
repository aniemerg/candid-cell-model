"""At matched NRAS and RASA1, vary the membrane HRAS cohort
and follow NRAS available to SHOC2. Count captured HRAS as GTP-loaded
until reset, with one RASA1. Each hydrolysis releases one phosphate.
A closed pulse excludes Golgi exchange and protein turnover. Total
hepatocyte abundance does not resolve membrane nucleotide states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_nras import RasRenewal, gef
from runs.contributions.l12_rasa1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HrasRenewal(RasRenewal):
    source = (
        "P01112 RHEA:19669 PMID 9020151. Assume shared SOS1 (Q07889) "
        "access and NRAS dilute exchange and intrinsic hydrolysis scales."
    )


class HrasEncounter(Component):
    source = (
        "PDB 1WQ1 H-Ras and p120GAP transition-state analog. Assume "
        "one accessible RASA1 per bound HRAS and borrow NRAS encounter, "
        "escape and hydrolysis rates. Buffer water and protons."
    )
    gap: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    encounter = cycle(rate=binding * gap * on,
                      per_cycle=[move(1, on, complex_), spend(1, gap)])
    escape = cycle(rate=release * complex_,
                   per_cycle=[move(1, complex_, on), form(1, gap)])
    reset = cycle(rate=hydrolysis * complex_,
                  per_cycle=[move(1, complex_, off), form(1, gap), form(1, pi)], publish_extent=True)


on, off, bound = (cell.stock(cytosol, name, U) for name in (
    "membrane_hras_gtp", "membrane_hras_gdp", "rasa1_hras_gtp",
))
parts: tuple[Component, ...] = (
    HrasRenewal(enzyme=gef, off=off, on=on, donor=gtp, displaced=gdp, pi=phosphate_c),
    HrasEncounter(gap=active, on=on, off=off, complex_=bound, pi=phosphate_c),
    Access(pool=on).named("hras_gtp_access"),
)
start: dict[Stock, Quantity] = {on: 0 * U, off: 0 * U, bound: 0 * U}
