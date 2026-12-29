"""Route eligible cytosolic InsP5 into the shared InsP6/5-IP7 cycle.

Q9H8X2 row 689791 (IDA, PMID 12084730), RHEA:20313. UniProt Q9H8X2
reports Km 0.43 micromolar for Ins(1,3,4,5,6)P5. Assume a local
conversion of 1 micromolar per U. Restrict the pooled NUDT3 input
to the isomer yielding that acceptor in this comparison. No ER luminal
exchange is inferred. Set the accessible fraction to zero for a wholly
incompatible product. Intermediate fractions assume rapid mixing.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nudt4 import ip6
from runs.contributions.l11_nudt3 import product as ip5
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InositolPentakisphosphateKinase(Component):
    source = (
        "Assume buffered Mg and linear ATP response. Match the synthetic "
        "DIPP1 saturated 1/T turnover at unit ATP to isolate IP5 limitation."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    accessible = parameter(1, within=(0, 1))
    half = parameter(0.43 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    _eligible = accessible * substrate
    convert = cycle(
        rate=activity * enzyme * atp * _eligible / (half + _eligible),
        per_cycle=[spend(1, substrate), spend(1, atp), form(1, product), form(1, adp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_ippk", U)
reaction = InositolPentakisphosphateKinase(enzyme=active, substrate=ip5, product=ip6,
                                          atp=atp_c, adp=adp_c)
supply = synthesis(active, 0.1 * U / T, source="Assume balanced active delivery at 1 U.")
loss = degradation(active, 0.1 / T, source="Borrow illustrative DIPP1 lifetime of 10 T.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# At fixed NUDT3 substrate, IPPK extent counts new ring equivalents
# entering the sum of IP6 and IP7, independent of repeated cycling.
start: dict[Stock, Quantity] = {active: 1 * U}
