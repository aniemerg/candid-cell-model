"""R-HSA-9770564. Human CF II reconstitution (Schäfer et al. 2018)
supports one CLP1 and one PCF11. Use the existing nuclear CLP1 supply.
While engaged with PCF11 assume it is unavailable for Tyr exon kinase
activity or free retirement. No ATP hydrolysis assigned to association.
The FOS cleavage model recruits one dimer and releases it intact. Count
CLP1 and PCF11 in that occupied state as well as free CF II.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_clp1 import active
from runs.nuclear_inventory import cell, nucleus


class CleavageFactorII(Component):
    source = (
        "Assume a 1 T pairing time at 0.25 U partner, a 2 T residence "
        "and 2/T access as for the CLP1 substrate. PCF11 synthesis and turnover in l04_pcf11_pas."
    )
    kinase: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    association = parameter(4 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(kinase, capacity=ceiling * kinase, grant=proportional)
    use = share(dimer, capacity=ceiling * dimer, grant=proportional)
    bind = cycle(rate=association * kinase * partner,
                 per_cycle=[spend(1, kinase), spend(1, partner), form(1, dimer)])
    detach = cycle(rate=release * dimer,
                   per_cycle=[spend(1, dimer), form(1, kinase), form(1, partner)])


pcf11 = cell.stock(nucleus, "free_pcf11", U)
dimer = cell.stock(nucleus, "clp1_pcf11", U)
parts: tuple[Component, ...] = (CleavageFactorII(kinase=active, partner=pcf11, dimer=dimer),)
start: dict[Stock, Quantity] = {pcf11: 0.25 * U, dimer: 0 * U}
