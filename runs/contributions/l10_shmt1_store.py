"""MAR08143. l06_mthfs owns the ATP-dependent recovery step.
At equal MTHFD1 and FTCD inputs, vary free glycine. SHMT1 can
divert methenyl-THF into 5-formyl-THF before GART delivery.
Glycine is retained. Each completed return through MTHFS conserves
a folate and its C1 unit while spending one ATP to ADP plus Pi.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_shmt1 import shmt1, glycine
from runs.contributions.l06_mthfs import methenyl, stored


class CytosolicFormylStorage(Component):
    source = (
        "P34896. PMID 2201683 glycine-dependent SHMT hydrolysis. "
        "Borrow the minor 0.05/T ceiling and 1 U occupancy scales "
        "of l03_shmt2_store for human cytosolic sites. Collapse "
        "biphasic product formation and assume low occupancy of the "
        "main serine reaction. Buffer water and proton exchange."
    )
    enzyme: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    turnover = parameter(0.05 / T, nonnegative=True)
    store = flow(source=ring, target=reserve,
                 rate=turnover * enzyme * signal / (1 * U + signal) * ring / (1 * U + ring),
                 publish_total=True)


parts: tuple[Component, ...] = (
    CytosolicFormylStorage(enzyme=shmt1, signal=glycine, ring=methenyl, reserve=stored),
)
start: dict[Stock, Quantity] = {}
