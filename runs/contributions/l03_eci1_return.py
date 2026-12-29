"""MAR03239 RHEA:23719. M-CSA 341 describes human ECI1
isomerization to trans-2. Retain l03_oleate_c14 forward flux
and ECI1 turnover. Use the GEM reversible alternative for C12
only and preserve the 3Z identity in the reverse direction.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_oleate_c14 import active, c12_enoyl, cis
from runs.contributions.l09_turnover import Access


class DodecenoylReturn(Component):
    source = (
        "Assume a tenfold preference for conjugated trans-2 at "
        "matched pools. Reverse coefficient is a sensitivity choice "
        "relative to 1/(U T) forward, not a measured equilibrium."
    )
    enzyme: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    back = parameter(0.1 / (U * T), nonnegative=True)
    shift = flow(source=trans, target=cis, rate=back * enzyme * trans, publish_total=True)


route = DodecenoylReturn(enzyme=active, trans=c12_enoyl, cis=cis)
parts: tuple[Component, ...] = (
    route, Access(pool=c12_enoyl).named("matrix_trans_c12_access"),
)
# At fixed lauroyl oxidation compare back=0 with reference.
# Each return temporarily diverts one C12 ester from ECHS1
# with no change to bound CoA or the redox balance.
start: dict[Stock, Quantity] = {}
