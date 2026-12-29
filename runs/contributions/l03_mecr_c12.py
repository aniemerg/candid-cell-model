"""MAR02149 RHEA:44965 Q9BV79. PMID 12654921 supports human
MECR activity on CoA thioesters in vitro. Keep access disabled
until an explicit comparison with C12 turnover. l03_eci1_return
owns the shared trans-2 pool and l06_mecr the active dimer.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_long_chain import c12, c12_enoyl
from runs.contributions.l03_mecr_c6 import CoaEnoylReduction, mecr, nadph, nadp


class LauroylReturn(CoaEnoylReduction):
    source = (
        "Use the C6 low-occupancy hypothesis at C12 with a separate "
        "exposure fraction. Buffer H+ and preserve bound CoA."
    )


route = LauroylReturn(enzyme=mecr, substrate=c12_enoyl, saturated=c12, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (route,)
# At equal cis-3 C12 input compare fraction 0 and 0.1. ECI1 supplies
# the trans-2 ester and each reduction diverts a chain from ECHS1
# using one NADPH. MCAD re-entry yields two ETF semiquinones.
start: dict[Stock, Quantity] = {}
