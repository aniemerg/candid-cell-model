"""PMID 14765198. Restrict to an optional M-phase-like repression
pulse. Transfer the reported U1 recognition interference to mature
human U1 via its SNRNP70 subunit. Do not assume dependence on the
CLK1 mark or remove SNRNP70 from the particle. Use dephosphorylated
SRSF10 in place of an equal fraction of splice-competent input in
l04_srsf3_choice. The phosphatase switch is upstream of this pulse.

At equal precursor supply compare ACTB and ALDH2 U1 capture.
One held complex counts one U1 and one repressor. No effect assigned
to particles already committed to splice-site recognition.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_u1 import free_u1
from runs.contributions.l05_cap import CapPartner
from runs.nuclear_inventory import cell, nucleus


class Srp38Repression(CapPartner):
    source = (
        "Assume occupied U1 transiently unavailable. Borrow 1 T "
        "encounter at unit repressor as for cassette recognition "
        "and 2 T residence for a reversible short-pulse comparison."
    )


repressor = cell.stock(nucleus, "dephosphorylated_srsf10", U)
held = cell.stock(nucleus, "u1_snrnp70_srsf10", U)
parts: tuple[Component, ...] = (
    Srp38Repression(cap=free_u1, partner=repressor, occupied=held, association=1 / (U * T)),
)
start: dict[Stock, Quantity] = {repressor: 0 * U, held: 0 * U}
