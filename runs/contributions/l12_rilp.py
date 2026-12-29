"""ORP1L-dependent retention of a second retrograde motor cohort.

R03 Q96NA2 623127 contributes_to GO:0032935 (IDA). PMID 19564404:
ORP1L senses cholesterol, permitting VAP-dependent motor release at
low sterol. Treat the existing accessible cholesterol pool as a proxy
for late-endosomal exposure under rapid exchange. No RILP consumption
of sterol, direct RILP sensing or physical transfer to ER inferred.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l08_kif3 import central, peripheral
from runs.contributions.l08_mcc import gtp as rab7
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_dynactin import dynein, dynactin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LateEndosomeMotor(Component):
    source = (
        "Assume preassembled RILP-ORP1L scaffold, abundant VAP and "
        "RAB7-GTP-dependent motor recruitment without appreciable Rab "
        "sequestration. Use one shared dynein and dynactin per scaffold. "
        "Borrow BICD2 association scale at unit Rab and a 1 T residence "
        "at low cholesterol. Hypothesize a twofold residence at 1 U. "
        "Use KIF3 positioning geometry and one ATP equivalent per trip."
    )
    sterol: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    peripheral: Stock = reads_amount(U)
    central: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    cargo = share(peripheral, capacity=ceiling * peripheral, grant=proportional)
    association = parameter(0.5 / (U * U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    sensitivity = parameter(1 / U, nonnegative=True)
    transport = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(
        rate=association * rab * scaffold * motor * adaptor,
        per_cycle=[spend(1, scaffold), spend(1, motor), spend(1, adaptor), form(1, engaged)],
    )
    unload = cycle(
        rate=release * engaged / (1 + sensitivity * sterol),
        per_cycle=[spend(1, engaged), form(1, scaffold), form(1, motor), form(1, adaptor)],
    )
    move_in = cycle(
        rate=transport * engaged * peripheral * atp,
        per_cycle=[spend(1, peripheral), spend(1, atp), form(1, central), form(1, adp)],
        publish_extent=True,
    )


scaffold = cell.stock(cytosol, "rilp_orp1l_available", U)
engaged = cell.stock(cytosol, "rilp_dynein_dynactin", U)
route = LateEndosomeMotor(
    sterol=cholesterol, rab=rab7, scaffold=scaffold, motor=dynein, adaptor=dynactin,
    engaged=engaged, peripheral=peripheral, central=central, atp=atp_c, adp=adp_c,
)
parts: tuple[Component, ...] = (route,)
# Supply scaffold to explore redistribution of pre-existing motor complexes.
# Count engaged in both motor balances during the short closed-cohort pulse.
start: dict[Stock, Quantity] = {scaffold: 0 * U, engaged: 0 * U}
