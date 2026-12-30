"""P27144. PMID 19766732 reports recombinant human AK4 AMP
phosphorylation with apparent AMP Km of 5.3 micromolar with ATP
or 1.4 micromolar with GTP. PMID 19130895 found no activity.
Leave the catalytic cohort off unless supplied and restrict to
initial forward rates at low ADP. No inference about ANT binding.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l03_mto1 import gdp
from runs.contributions.l03_rars2 import amp
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixAK4(Component):
    source = (
        "For AMP only, use a sensitivity scale of 10 micromolar/U, "
        "giving 0.53 and 0.14 U. Assume equally competitive ATP and "
        "GTP sites with 1 U half saturation and a shared 1/T turnover "
        "scale. Allow two unit AMP demands per T before proportional "
        "allocation. Buffer magnesium and omit other base substrates."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    ka = parameter(0.53 * U, nonnegative=True)
    kg = parameter(0.14 * U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    routes = share(acceptor, capacity=ceiling * acceptor, grant=proportional)
    _common = turnover * enzyme / (1 * U + atp + gtp)
    adenine = cycle(
        rate=_common * atp * acceptor / (ka + acceptor),
        per_cycle=[spend(1, atp), spend(1, acceptor), form(2, adp)],
        publish_extent=True,
    )
    guanine = cycle(
        rate=_common * gtp * acceptor / (kg + acceptor),
        per_cycle=[spend(1, gtp), spend(1, acceptor), form(1, adp), form(1, gdp)],
        publish_extent=True,
    )


active = cell.stock(matrix, "competent_ak4", U)
route = MatrixAK4(enzyme=active, acceptor=amp, atp=atp_m, adp=adp_m, gtp=gtp, gdp=gdp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional import of catalytically competent AK4."),
    degradation(active, 0.05 / T, source="Borrow RARS2 mean lifetime 20 T."),
)
# Compare a unit active pulse after RARS2 loading. ADP becomes available
# for ATP synthesis, GTP also supplies MTO1. ATP + ADP + AMP and
# GTP + GDP are independently conserved by both routes.
start: dict[Stock, Quantity] = {active: 0 * U}


# AK4 (UniProt P27144, RHEA:24036) supplies the matrix pool read by MatrixAK4.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_ak4 = measured_lifetime("AK4", active)
parts = life_ak4.renew(parts)
start.update(life_ak4.start)
expression_birth = expression_sources.replace_supply(
    parts, "AK4", life_ak4.arrival, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
