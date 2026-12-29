"""CPX-26612, PMIDs 36103578 and 16980972. Select the inferred
ASF1A carrier variant with one H3.1-H4 pair. Treat cytosolic ASF1A
and ASF1B as equally competent for cargo loading and IPO4 import.
After nuclear release the A cohort can enter sNASP shielding before
CAF-1 handoff. No conversion of cytosolic free ASF1A to nuclear free
chaperone without cargo in this pulse.

Compare sNASP occupancy and K9-free site arrival across ASF1A inputs
at limiting histone and IPO4. Include cargo and loaded in ASF1A and
histone totals. Loaded holds one carrier until Ran-driven entry.
Both variants return IPO4 via the same RanGAP-sensitive complex.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_asf1a import held
from runs.contributions.l02_ipo4 import AsfHistoneLoading, HistoneImport, dimer, carrier, returning, x
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


asf, cargo, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cytosolic_asf1a", "cytosolic_asf1a_h31_h4", "ipo4_asf1a_h31_h4",
))
parts: tuple[Component, ...] = (
    Access(pool=dimer).named("cytosolic_asf1_choice"),
    Access(pool=loaded).named("ipo4_asf1a_release"),
    AsfHistoneLoading(subunit=asf, partners=dimer, complete=cargo).named("cytosolic_asf1a_binding"),
    HistoneImport(cargo=cargo, carrier=carrier, bound=loaded, ran=x.ran_gtp,
                  returning=returning, delivered=held).named("ipo4_asf1a_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
