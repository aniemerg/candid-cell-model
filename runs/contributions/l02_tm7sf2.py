"""TM7SF2 couples a sterol intermediate pulse to NADPH and SCAP traffic.

R03 O76062 row 78325 (IEA, RHEA:18561). Model reduction of 4,4-dimethyl
cholesta-8,14,24-trienol to the 8,24-diene on the ER membrane. Borrow
cytosolic NADPH access from the homolog structure doi:10.1038/nature13797.
Protons are buffered. Stop at the intermediate, without equating it to
cholesterol or feeding it back as the INSIG1 retention signal.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, reads_amount, reads_flow, spend
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l11_insig1 import golgi2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SterolReduction(Component):
    source = (
        "PMC7049974 reports sterol-sensitive TM7SF2 expression in human "
        "cell lines. Use Golgi SREBF2-SCAP abundance as a positive proxy "
        "for cleavage and nuclear signal. Lump transcription, delivery and "
        "activation into a doubling of supply at 1 U signal, assuming "
        "negligible delay. No assignment of LBR activity to TM7SF2."
    )
    signal: Stock = reads_amount(U)
    arrival: Flow = reads_flow(U / T)
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    gain = parameter(1 / U, nonnegative=True)
    expression = control(target=arrival, replace=arrival.baseline * (1 + gain * signal))
    # 1 T conversion at unit enzyme and NADPH, faster than protein replacement.
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(
        rate=activity * active * substrate * donor,
        per_cycle=[spend(1, substrate), spend(1, donor), form(1, product), form(1, spent)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_tm7sf2", U)
triene = cell.stock(cytosol, "er_ff_mas", U)
diene = cell.stock(cytosol, "er_t_mas", U)
supply = synthesis(active, 0.25 * U / T, source="Balance uninduced renewal at 1 U.")
loss = degradation(active, 0.25 / T, source="Assume a 4 T mean lifetime with fixed background sterols.")
route = SterolReduction(signal=golgi2, arrival=supply.produce, active=active,
                         substrate=triene, product=diene, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (supply, loss, route)
# Compare diene delivery at matched NADPH and triene pulses with altered
# SREBF2 retention. Triene plus diene is conserved. No tracer by default.
start: dict[Stock, Quantity] = {active: 1 * U, triene: 0 * U, diene: 0 * U}
