"""MAR03239 RHEA:23719. M-CSA 341 describes human ECI1
isomerization to trans-2. Retain l03_oleate_c14 forward flux
and ECI1 turnover. Use the GEM reversible alternative for C12
with a 3Z product. MAR03298 RHEA:45755 returns C10 to 3E
instead. Both use the existing ECI1 supply and loss.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_oleate_c14 import active, c12_enoyl, cis
from runs.contributions.l03_decr1 import target, three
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


class DecenoylReturn(Component):
    source = (
        "Assume a tenth of the l03_decr1 trans-3 to trans-2 "
        "coefficient. Use the same sensitivity ratio as C12 "
        "without inferring a measured preference."
    )
    enzyme: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    back = parameter(0.05 / (U * T), nonnegative=True)
    shift = flow(source=two, target=three, rate=back * enzyme * two, publish_total=True)


# Compare ECHS1 access after DECR1 reduction at fixed NADPH.
# Returning to trans-3 does not regenerate the conjugated diene.
c10 = DecenoylReturn(enzyme=active, two=target, three=three)
route = DodecenoylReturn(enzyme=active, trans=c12_enoyl, cis=cis)
parts: tuple[Component, ...] = (
    c10, Access(pool=target).named("matrix_trans_c10_access"),
    route, Access(pool=c12_enoyl).named("matrix_trans_c12_access"),
)
# At fixed lauroyl oxidation compare back=0 with reference.
# Each return temporarily diverts one C12 ester from ECHS1
# with no change to bound CoA or the redox balance.
start: dict[Stock, Quantity] = {}
