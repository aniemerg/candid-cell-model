"""A graded epithelial polarity hypothesis, without kinase activation.

CPX-6168 Description (ECO:0005547) links lateral SCRIB to PAR localization.
PII S0002944010603318 reports delayed junction reassembly in SK-CO15 cells
after Scribble depletion independent of Lgl1/Dlg1. PMC2171311 found retained
gp135 polarity in MDCK II. Model positioning of SCRIB, without requiring a
fixed DLG1:LLGL2:SCRIB complex or treating loss as total polarity collapse.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions import l02_polarity as par, l08_ap1b as ap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LateralPosition(Component):
    source = (
        "Assume reversible localization over the junction assembly interval. "
        "Limit the existing PAR assembly via available partner sets, leaving "
        "its release unchanged. Hypothesize junctional PAR improves access to "
        "basolateral delivery sites, without assigning direct AP1B binding."
    )
    mobile: Stock = reads_amount(U)
    lateral: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    # Match l02_polarity localization timescale. At 1 U mobile PAR3,
    # half-rate assembly without lateral SCRIB, full rate at 0.5 U.
    dock = parameter(1 / T, nonnegative=True)
    leave = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.5 / T, nonnegative=True)
    support = parameter(1 / (U * T), nonnegative=True)
    # Assume at least half of l08_ap1b delivery capacity is independent.
    residual = parameter(0.4 / T, nonnegative=True)
    gain = parameter(0.8 / (U * T), nonnegative=True)
    # Share mobile SCRIB with DLG4-LLGL2 recruitment in l12_scribble.
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(mobile, capacity=ceiling * mobile, grant=proportional)
    localize = flow(source=mobile, target=lateral, rate=dock * mobile)
    depart = flow(source=lateral, target=mobile, rate=leave * lateral)
    assemble = share(partners, capacity=(basal + support * lateral) * partners, grant=proportional)
    deliver = share(cargo, capacity=(residual + gain * junction) * cargo, grant=proportional)


mobile = cell.stock(cytosol, "mobile_scrib", U)
lateral = cell.stock(cytosol, "lateral_scrib", U)
position = LateralPosition(
    mobile=mobile, lateral=lateral, partners=par.partners, junction=par.junction, cargo=ap.loaded,
)
parts: tuple[Component, ...] = (position,)
# Preserve the initial 1 U from l12_scribble. Add PAR3, partners and Golgi cargo
# (1 U each). Holding SCRIB mobile should delay junction and surface arrival.
# Count mobile, lateral and DLG-associated SCRIB against l06_oscrib supply.
start: dict[Stock, Quantity] = {mobile: 1 * U, lateral: 0 * U}
