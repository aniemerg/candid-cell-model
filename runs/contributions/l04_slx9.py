"""Reserve pre-40S particles on SLX9 until export machinery is available.

R03 Q9NSI2 GO:0030688 and nucleolar IDA 712537. Structural analysis of
human HEK293 and yeast intermediates (PMID 36321656) places SLX9 late
in nucleoplasmic pre-40S formation. Assume an SLX9-bound fraction
can feed the existing RIOK2 export state. Pool any overlap of these
factors and SLX9 return into one handoff. The structures do not establish
direct transfer. Keep other paths and both existing allocation ceilings.

One SLX9 and one pre-40S per occupied unit. RIOK2 remains with the
exporting particle, whose release is handled by l06_riok2. Use the
RIOK2 capture scale of 2/(U T) for binding. At baseline 0.2 U free
RIOK2 choose 1/T transfer, comparable to the pooled maturation delay.
Closed short-lived comparison of 0.1 U factor against 0.25 U processome
capacity, with synthesis and turnover of this accessory factor omitted.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_processome as ss, l06_riok2 as rio
from runs.nuclear_inventory import cell, nucleus


class Slx9Handoff(Component):
    source = "Q9NSI2. Assume only captured particles wait for the explicit RIOK2 handoff."
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    riok2: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    transfer = parameter(5 / (U * T), nonnegative=True)
    capture = cycle(
        rate=binding * factor * precursor,
        per_cycle=[spend(1, factor), spend(1, precursor), form(1, bound)], publish_extent=True,
    )
    handoff = cycle(
        rate=transfer * bound * riok2,
        per_cycle=[spend(1, bound), spend(1, riok2), form(1, loaded), form(1, factor)],
        publish_extent=True,
    )


available = cell.stock(nucleus, "available_slx9", U)
bound = cell.stock(nucleus, "slx9_pre40s", U)
delivery = Slx9Handoff(
    factor=available, precursor=ss.immature, bound=bound, riok2=rio.factor, loaded=rio.loaded,
)
parts: tuple[Component, ...] = (delivery,)
start: dict[Stock, Quantity] = {available: 0.1 * U, bound: 0 * U}
