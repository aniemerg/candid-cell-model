"""Membrane Ral nucleotide exchange regulates tethering before SNARE pairing.

Q5JS13 rows 467265 (IDA), 467272 (IEA). In 293T cells RalGPS-mediated
Ral activation depends on membrane targeting (PMID 10747847). Use a net
supply of competent membrane-associated GEF on the cytosolic face. Choose
RalA from RalA-Sec5-dependent surface return in replated cells (PMC2822103).
Extending that connection to the generic EXOC6B cohort is hypothetical.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l08_bloc3 import BlocExchange
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_exocyst import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RalExchange(BlocExchange):
    source = (
        "Q5JS13. Reuse the GDP displacement and intrinsic reset equations "
        "of BlocExchange for a conserved pulse of RalA. Assume the same "
        "exchange and reset scales, with one shared GTP spent per exchange."
    )


class RalTethering(Component):
    source = (
        "PMC2822103. Assume rapid reversible RalA effector engagement. Cap "
        "existing tethering by recruitable sites per T. Basal access allows "
        "half the initial request at 1 U vesicles. Another 0.5 U active RalA "
        "allows the full request. No additional draw on ATP or RalA here."
    )
    active: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    basal = parameter(0.5 / T, nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    access = share(sites, capacity=(basal + recruitment * active) * sites, grant=proportional)


class RalGdpAccess(Component):
    source = "Synthetic proportional allocation of RalA-GDP between exchange factors above 2/T."
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    sharing = share(pool, capacity=ceiling * pool, grant=proportional)


gef = cell.stock(cytosol, "membrane_ralgps1", U)
inactive = cell.stock(cytosol, "rala_gdp", U)
active = cell.stock(cytosol, "rala_gtp", U)
exchange = RalExchange(gef=gef, inactive=inactive, active=active, donor=gtp, displaced=gdp)
access = RalTethering(active=active, sites=free)
supply = synthesis(gef, 0.05 * U / T, source="Assume net delivery balancing loss at 0.5 U.")
loss = degradation(gef, 0.1 / T, source="Assume the same 10 T lifetime as the MCC GEF.")
# RALGPS1 here and Ras-recruited RGL1 in l04_rgl1_ppara both draw on RalA-GDP.
parts: tuple[Component, ...] = (exchange, access, supply, loss, RalGdpAccess(pool=inactive).named("rala_gdp_access"))
# Add a defined RalA cohort (e.g. 1 U inactive) to the basal route to
# compare GTP consumption, tether extent and release of recycled exocyst.
start: dict[Stock, Quantity] = {gef: 0.5 * U, inactive: 0 * U, active: 0 * U}
