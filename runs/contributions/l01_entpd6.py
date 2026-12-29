"""Recycle Golgi UDP as the existing counterion for sugar import.

Each hydrolysis consumes one glycosyltransferase byproduct, releasing
one lumenal UMP and Pi. Compare SLC35A5-supported and SLC35D4 transport
with the same initial counterion supply. Include exported UMP in the
uridine balance. No mixing of lumenal phosphate with cytosolic Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_slc35a5 import counter
from runs.protein_turnover import synthesis, degradation


class GolgiUdpHydrolysis(Component):
    source = (
        "R03 O75354 66901 (Golgi, IDA), RHEA:64876. PMID 10948193, "
        "human NTPDase6 expressed in COS-1 cells. Select the membrane "
        "cohort with lumenal substrate access. Restrict the pulse to UDP "
        "without assuming other substrates are absent. Buffer water "
        "and divalent ions. Set a 1 T half-life at unit enzyme by matching "
        "the order of the Golgi glycosyltransferase turnover rates."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    hydrolysis = parameter(0.693 / (U * T), nonnegative=True)
    recycle = cycle(
        rate=hydrolysis * enzyme * substrate,
        per_cycle=[spend(1, substrate), form(1, ump), form(1, phosphate)], publish_extent=True,
    )


active = golgi_stock("membrane_entpd6")
phosphate = golgi_stock("phosphate")
route = GolgiUdpHydrolysis(enzyme=active, substrate=udp, ump=counter, phosphate=phosphate)
supply = synthesis(active, 0.05 * U / T, source="Assume ER transit and Golgi insertion at steady state.")
loss = degradation(active, 0.05 / T, source="Assume 20 T lifetime as for GALNT1, including shedding.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, phosphate: 0 * U}
