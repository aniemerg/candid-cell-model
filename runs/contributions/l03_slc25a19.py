"""Q9HC21 RHEA:73383, PMIDs 17035501 and 18280798.

l06_tpk1 owns forward thiamine diphosphate import and carrier supply.
Add the opposite 1:1 counterexchange with the same available carrier.
A finite extra apo DHTKD1 cohort can intercept free matrix cofactor
before its return or PDC loading. Count one retained diphosphate per
catalytic site until retirement with the protein. The originally
preloaded DHTKD1 stock and its effective replacement remain separate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_dhtkd1 import active
from runs.contributions.l06_tpk1 import carrier, delivery, tpp_m, tpp_c, tmp_m, tmp_c
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ThiaminePartition(Component):
    source = (
        "Assume symmetric dilute exchange under equal volume conventions. "
        "Borrow PDC loading timescale, buffered Mg and slow loss of "
        "unloaded apo sites. Share free TPP at three reference demands/T."
    )
    transporter: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    entering: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(inside, capacity=ceiling * inside, grant=proportional)
    exchange = cycle(
        rate=delivery.exchange * transporter * inside * entering,
        per_cycle=[move(1, inside, outside), move(1, entering, returned)], publish_extent=True,
    )
    load = cycle(
        rate=delivery.association * apo * inside,
        per_cycle=[spend(1, apo), spend(1, inside), form(1, holo)], publish_extent=True,
    )


apo = cell.stock(matrix, "apo_dhtkd1_sites", U)
route = ThiaminePartition(transporter=carrier, inside=tpp_m, outside=tpp_c, entering=tmp_c,
                          returned=tmp_m, apo=apo, holo=active)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {apo: 0 * U}
