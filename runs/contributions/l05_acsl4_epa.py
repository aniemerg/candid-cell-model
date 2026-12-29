"""MAR00361 RHEA:67849. Optional free cytosolic EPA after
uptake, separate from matrix ACOT2 product. At fixed FADS1 input
compare ELOVL2 product and malonyl remaining for FASN. One C20
group per ester with one CoA retained and one ATP to AMP and PPi.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_acsl4 import LongAcidActivation, active, coa, atp_c, amp, ppi
from runs.contributions.l10_elovl2 import epa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EpaActivation(LongAcidActivation):
    source = (
        "PMID 31061331 recombinant human ACSL4V1 apparent Vmax/Km "
        "0.137 vs 0.702 mL/min/mg for EPA vs arachidonate. Assume "
        "V1-like sites, scale only relative dilute slope from the "
        "1/(U³ T) arachidonate reference. Mg buffered."
    )


acid = cell.stock(cytosol, "eicosapentaenoate", U)
parts: tuple[Component, ...] = (
    EpaActivation(enzyme=active, acid=acid, free=coa, acyl=epa,
                  atp=atp_c, amp=amp, ppi=ppi, k=(0.137 / 0.702) / (U * U * U * T)),
)
start: dict[Stock, Quantity] = {acid: 0 * U}
