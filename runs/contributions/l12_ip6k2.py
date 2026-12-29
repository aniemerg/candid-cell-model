"""The NUDT4 cytosolic InsP6 pool can cycle through 5-IP7.

R03 Q9UHH9 743472 (IDA) and 743488 (TAS, R-HSA-1855224).
PMID 18355727, NMR and mass analysis of mammalian IP6K products:
distinguish 5-triphosphoinositol pentakisphosphate from the more common
bis-diphosphate isomer. Its physiological yield remains uncertain.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nudt4 import ip6 as six, ip7 as seven
from runs.contributions.l11_nudt3 import enzyme as dipp1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IP6Branch(Component):
    source = (
        "doi:10.1002/1873-3468.70394 Table 3, human DIPP1 5-IP7 Km "
        "0.052 micromolar. Assume 0.1 micromolar per U locally. Reuse "
        "NUDT3 capacity with its synthetic 1/T turnover in a separate "
        "pulse without PP-InsP4. No joint enzyme saturation inferred. "
        "Set the second kinase request to one tenth the first at unit "
        "stocks to explore a minor triphosphate route. Water buffered."
    )
    kinase: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    triple: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    # IP6K1 and IP6K2 draw from a common pool, as do both DIPP enzymes.
    precursors = share(six, capacity=ceiling * six, grant=proportional)
    access = share(seven, capacity=ceiling * seven, grant=proportional)
    first = parameter(1 / (U * U * T), nonnegative=True)
    second = parameter(0.1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    half = parameter(0.52 * U, within=(0.001, 1000))
    charge = cycle(rate=first * kinase * atp * six,
                   per_cycle=[spend(1, six), spend(1, atp), form(1, seven), form(1, adp)])
    extend = cycle(rate=second * kinase * atp * seven,
                   per_cycle=[spend(1, seven), spend(1, atp), form(1, triple), form(1, adp)],
                   publish_extent=True)
    reverse = cycle(rate=hydrolysis * hydrolase * seven / (half + seven),
                    per_cycle=[spend(1, seven), form(1, six), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_ip6k2", U)
triple = cell.stock(cytosol, "five_ppp_insp5", U)
branch = IP6Branch(kinase=active, hydrolase=dipp1, six=six, seven=seven, triple=triple,
                   atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    branch,
    synthesis(active, 0.1 * U / T, source="Balance assumed 1 U kinase."),
    degradation(active, 0.1 / T, source="Borrow illustrative DIPP1 lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, triple: 0 * U}
