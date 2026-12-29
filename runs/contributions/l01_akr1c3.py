"""A cytosolic 3-alpha reduction channel alongside reversible DHRS9.

Use the existing free DHT and 3-alpha,17-beta diol. Track only flux
forming this stereoisomer. Other AKR products and conjugated steroids
are outside this pulse. Each reversal by oxidative DHRS9 moves a reducing
equivalent to NADH after one NADPH has been used here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_dhrs9 import dht, diol
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AlphaReduction(Component):
    source = (
        "P42330 265354 EXP. PMC2665056 Table 1, human cytosolic AKR "
        "product profiles distinguish free DHT from conjugates. Assume "
        "NADPH-dependent reduction and buffered protons. Use a weak "
        "partial rate, 0.01 U/T at 0.1 U DHT and unit enzyme and donor "
        "(one tenth the illustrative maximum of shared DHRS9)."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    reduce = cycle(
        rate=activity * enzyme * substrate * donor,
        per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_akr1c3", U)
route = AlphaReduction(enzyme=active, substrate=dht, product=diol, donor=nadph, spent=nadp)
supply = synthesis(active, 0.05 * U / T, source="Assume steady unit active abundance.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative PTGR1 lifetime of 20 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}
