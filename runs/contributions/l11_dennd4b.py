"""In polarized cells omit GLUT4 input, set generic Rab15 diversion
to zero and compare rapid TFRC reuse and REP15 delivery at equal
Rab10-GDP across DENND4B inputs. Each diverted receptor still carries
one apo ligand. No second iron delivery occurs on diversion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_rab15 import returning1, waiting
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dennd4c import resting, active, gtp, gdp, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class BasolateralRab(Component):
    source = (
        "O75064 PMID 20937701 Rab10 exchange by DENND4 proteins "
        "on Golgi-adjacent tubules. PMID 16641372 polarized MDCK "
        "cells support Rab10-dependent transfer from basolateral "
        "early to common endosomes. Approximate common endosome "
        "by the available recycling compartment. Select human "
        "DENND4B, assuming rapid Rab membrane access. Match DENND4C "
        "unit exchange, one Rab hydrolysis per cargo and 1/T "
        "diversion at 1 U Rab10-GTP as for Rab15. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    common: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    routing = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(rate=exchange * enzyme * resting * donor,
                     per_cycle=[move(1, resting, active), move(1, donor, released)], publish_extent=True)
    divert = cycle(rate=routing * active * early,
                   per_cycle=[move(1, active, resting), move(1, early, common), form(1, pi)],
                   publish_extent=True)


gef = cell.stock(cytosol, "tubular_dennd4b", U)
parts: tuple[Component, ...] = (
    BasolateralRab(enzyme=gef, resting=resting, active=active, donor=gtp, released=gdp,
                   pi=phosphate_c, early=returning1, common=waiting),
    Access(pool=resting).named("rab10_exchange_access"),
    synthesis(gef, 0 * U / T, source="Optional epithelial DENND4B cohort."),
    degradation(gef, 0.1 / T, source="Borrow DENND4C 10 T lifetime."),
)
start: dict[Stock, Quantity] = {gef: 0 * U}
