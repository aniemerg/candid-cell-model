"""R-HSA-879384. Select CAPZA2 as alternative to CAPZA1 in a
single alpha:beta cap. PMID 28899994 supports hair-bundle CAPZB
and end capping. Alpha isoform proportions are unspecified.
Hepatocyte copies and lifetimes do not calibrate this pulse.

At matched CAPZB vary free CAPZA2. Compare CAPZA1:CAPZB available
for twinfilin, barbed-end elongation and total cap occupancy.
Count one chain of each type in dimer and cap. Cap also holds
one terminal polymer unit and one already available end.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_capza1 import CapZAssembly, CapZProtection, beta, vacant, filament
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaTwoPair(CapZAssembly):
    source = "Assume equal CAPZB binding by either alpha form, 1/(U T) capture and 2 T residence."


class AlphaTwoCap(CapZProtection):
    source = "Borrow CAPZA1 effective 1/(U² T) end capture and 0.25/T release without calcium gating."


alpha, dimer, cap = states = tuple(
    cell.stock(cytosol, key, U) for key in
    ("free_capza2", "capza2_capzb", "capza2_capzb_terminal_actb")
)
parts: tuple[Component, ...] = (
    Access(pool=beta).named("capzb_chain_access"),
    Access(pool=dimer).named("capza2_dimer_access"),
    AlphaTwoPair(first=alpha, second=beta, pair=dimer),
    AlphaTwoCap(complexed=dimer, end=vacant, actin=filament, protected=cap),
    # Basal uncapping and the CARMIL1 stripping of l02b_carmil1_capz both
    # spend the CAPZA2 cap. One policy, here with its owner.
    Access(pool=cap).named("capza2_terminal_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
