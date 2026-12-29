"""R-HSA-9664850, PMID 26344566. In mammalian cells PEX5
recruits ATM to the peroxisomal surface. Use the existing short
receptor as the PTS1-binding cohort, excluding simultaneous ACOT4
capture. Do not send the kinase into the matrix. Count a complex
in both cytosolic receptor and ATM totals.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_pex5 import pex5, available
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AtmBinding(Component):
    source = (
        "Assume one competent cytosolic ATM monomer per PEX5. "
        "Borrow PTS1 unit-input encounter and 2 T reversible residence. "
        "Binding alone does not consume ATP or modify the receptor."
    )
    kinase: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=encounter * kinase * receptor,
                 per_cycle=[spend(1, kinase), move(1, receptor, bound)])
    release = cycle(rate=off * bound,
                    per_cycle=[form(1, kinase), move(1, bound, receptor)])


class PeroxisomalMark(Component):
    source = (
        "R-HSA-9664862. One activated ATM dimer per PEX5 "
        "in this conditional pulse. Borrow l08_pts1 1/(U T) "
        "docking and transfer at 1/T per unit ATP. Retain the "
        "dimer and import site with pS141-PEX5, excluding normal "
        "receptor recycling while the complex remains occupied."
    )
    incoming: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    # R-HSA-9664879, PMID 20966255. Count one additional ATM
    # per recruited monomer under permissive redox conditions.
    # Treat oxidation as buffered, with a 1 T unit encounter as
    # for PEX5 capture. Each active site now holds TWO ATM.
    monomer: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    docked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    arrival = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=arrival * incoming * vacant,
                 per_cycle=[move(1, incoming, monomer), spend(1, vacant)])
    activate = cycle(rate=pairing * monomer * partner,
                     per_cycle=[move(1, monomer, docked), spend(1, partner)])
    mark = cycle(rate=transfer * docked * atp,
                 per_cycle=[move(1, docked, marked), move(1, atp, adp)], publish_extent=True)


monomer = cell.stock(cytosol, "peroxisomal_atm_monomer_pex5", U)
docked = cell.stock(cytosol, "peroxisomal_atm_dimer_pex5", U)
marked = cell.stock(cytosol, "peroxisomal_atm_dimer_pS141_pex5", U)
atm = cell.stock(cytosol, "pex5_accessible_atm", U)
bound = cell.stock(cytosol, "atm_pex5", U)
parts: tuple[Component, ...] = (
    AtmBinding(kinase=atm, receptor=pex5, bound=bound),
    PeroxisomalMark(monomer=monomer, partner=atm, incoming=bound, vacant=available, docked=docked, marked=marked,
                    atp=atp_c, adp=adp_c),
    Access(pool=bound).named("atm_pex5_access"),
    Access(pool=pex5).named("free_pex5_access"),
    Access(pool=atm).named("cytosolic_atm_access"),
    synthesis(atm, 0 * U / T, source="Conditional pulse of PEX5-binding ATM."),
    degradation(atm, 0.1 / T, source="Assume 10 T idle lifetime, bound ATM protected."),
)
start: dict[Stock, Quantity] = {monomer: 0 * U, docked: 0 * U, marked: 0 * U, atm: 0 * U, bound: 0 * U}
