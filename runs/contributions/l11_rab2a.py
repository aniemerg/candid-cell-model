"""A RAB2A pulse affects the existing STX17 fusion step, upstream of PPT1.

Compare equal preloaded active and inactive Rab amounts in separate
l09_phagophore cargo pulses. Count delivery by fusion.fuse.extent, and
follow the resulting processing demand in l09_ppt1. Tether availability
is a ceiling on that same route so no additional lysosomal slot is spent.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l09_phagophore import closed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Rab2Tethering(Component):
    source = (
        "R03 P61019 rows 325516 (IDA), 325517 (ISS). J Cell Biol "
        "216:1937 (2017), Rab2-HOPS association and lysosomal delivery "
        "in flies and human cells support a positive tethering effect. "
        "Pool HOPS into a linear gain. Allow other tethers at half the "
        "initial STX17 hazard (0.5/T at 0.25 U SNARE and 1 U capacity). "
        "Assume 1 U active Rab can restore that hazard with headroom. "
        "Use a single prebound nucleotide round with the illustrative "
        "0.25/T reset of l08_mcc. No new GTP, protein turnover or ER "
        "export role (NOT 325465). Phosphate and water implicit."
    )
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    sealed: Stock = reads_amount(U)
    basal = parameter(0.25 / T, nonnegative=True)
    gain = parameter(0.5 / (U * T), nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    reset = flow(source=active, target=inactive, rate=hydrolysis * active, publish_total=True)
    access = share(sealed, capacity=(basal + gain * active) * sealed, grant=proportional)


active = cell.stock(cytosol, "autophagosomal_rab2a_gtp", U)
inactive = cell.stock(cytosol, "rab2a_gdp", U)
tethering = Rab2Tethering(active=active, inactive=inactive, sealed=closed)
parts: tuple[Component, ...] = (tethering,)
# A supplied unit maintains room for the initial fusion demand during
# the first two T. This reference level does not estimate abundance.
start: dict[Stock, Quantity] = {active: 1 * U, inactive: 0 * U}
