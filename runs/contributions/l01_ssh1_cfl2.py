"""Return cytosolic CFL2 to the ACTC1 disassembly route.

OPM-Q8WYL5-Q9Y281. PMID 12684437 supports SSH1-dependent
cofilin Ser3 recovery in growth cones. Borrow family activity for
cytosolic CFL2 in the l12_cfl2 cardiac context. Isoform-specific
efficiency there is unknown. Exclude nuclear CFL2. Hepatocyte protein
lifetimes (PMID 29449567) do not set cardiac pulse kinetics.

At fixed active LIMK1 compare ADP-actin return and seven-actin
assembly with different SSH1 supply. Free plus pSer3 CFL2 stays
constant. Each recovered unit releases one phosphate originally
supplied by LIMK1. No extra actin flux or enzyme synthesis here.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l01_actc1 import mature
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_cfl2 import free, marked
from runs.contributions.l12_ssh1 import CofilinRecovery, active


class MuscleRecovery(CofilinRecovery):
    source = (
        "PMC2172350 full-length SSH1 F-actin response. Transfer the "
        "tenfold gain, assumed 1 U half-effect and 0.1/(U T) basal "
        "scale to undecorated ACTC1. Assume dilute cofilin substrates "
        "and low SSH1 occupancy. Water buffered."
    )


parts: tuple[Component, ...] = (
    MuscleRecovery(phosphatase=active, inactive=marked, free=free, polymer=mature, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {}
