"""Human-GEM MAR04458, Q99798, RHEA:10231. ACO2 can release cis-aconitate.

Keep l06_fdxr's net citrate/isocitrate interconversion for encounters
without intermediate escape. This branch only accounts for the free
intermediate exchanging with citrate, with one solvent water buffered.
IUBMB EC 4.2.1.3 (https://iubmb.qmul.ac.uk/enzyme/EC4/2/1/3.html)
gives citrate:isocitrate:aconitate 91:6:3, used as a conditional
partition in the same effective matrix volume, not an in vivo ratio.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_pdk4 import citrate
from runs.contributions.l06_fdxr import holo
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class FreeAconitate(Component):
    source = (
        "Assume hydration at 1/T per U holo ACO2 to match the existing "
        "reverse ACO2 timescale. Preserve the 3:91 free partition."
    )
    loaded: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    release = flow(source=acid, target=cis, rate=(3 / 91) * k * loaded * acid, publish_total=True)
    hydrate = flow(source=cis, target=acid, rate=k * loaded * cis, publish_total=True)


cis = cell.stock(matrix, "cis_aconitate", U)
branch = FreeAconitate(loaded=holo, acid=citrate, cis=cis)
parts: tuple[Component, ...] = (branch,)
# With loaded ACO2 and a citrate pulse, release lowers citrate available
# for SLC25A1 versus k=0. Both directions conserve one C6 per exchange.
start: dict[Stock, Quantity] = {cis: 0 * U}
