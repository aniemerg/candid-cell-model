"""MAR08857. PMID 15082721, human HFRC1 in yeast, apparent
UDP-glucose Km 2.1 µM. Mammalian transport supports the same
substrate. Use 0.21 U with l02_slc35d2's 10 µM/U assumption.
Keep Golgi donor separate from ER and cytosolic UDP-glucose.

Compare GALE substrate and MFNG access with varying luminal UMP.
Each net Golgi import returns one cytosolic UMP and takes one
UDP-glucose from glycogen synthesis. Count donor across both
sides during exchange. Luminal utilization remains unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_slc35d2 import active, donor, counter, ump, golgi_stock
from runs.contributions.l10_glycogen import udp_glucose


class GolgiGlucoseExchange(Component):
    source = (
        "Use sites remaining after l02_slc35d2 UDP-GlcNAc occupancy. "
        "Mirror this factor on both directions. Assume symmetric binding, "
        "equal effective volumes, dilute UMP and 1/T saturated donor "
        "turnover at unit UMP. Use the existing carrier supply and loss."
    )
    sites: Stock = reads_amount(U)
    competing: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cyt_ump: Stock = reads_amount(U)
    lum_ump: Stock = reads_amount(U)
    half = parameter(0.21 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    _free = sites * (0.8 * U) / (0.8 * U + competing)
    _rate = activity * _free / (half + cyt + lumen)
    enter = cycle(rate=_rate * cyt * lum_ump,
                  per_cycle=[move(1, cyt, lumen), move(1, lum_ump, cyt_ump)], publish_extent=True)
    leave = cycle(rate=_rate * lumen * cyt_ump,
                  per_cycle=[move(1, lumen, cyt), move(1, cyt_ump, lum_ump)], publish_extent=True)


local = golgi_stock("udp_glucose")
route = GolgiGlucoseExchange(sites=active, competing=donor, cyt=udp_glucose, lumen=local,
                             cyt_ump=ump, lum_ump=counter)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {local: 0 * U}
