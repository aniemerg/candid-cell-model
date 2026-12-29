"""MAR03086 RHEA:28359 Q15067. At matched C14 input compare
laurate release and octanoylcarnitine formation. Count two acetyl
units per C12 reaching C8 with two NADH and two peroxide. CROT
then frees one CoA. Do not reinterpret the unspecified C10 pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_px_lauroyl import c12, px, turn
from runs.contributions.l10_crot import PeroxisomalCarnitineTransfer, active, carnitine, ester
from runs.nuclear_inventory import cell


class OctanoylHandoff(PeroxisomalCarnitineTransfer):
    source = (
        "Q9UKG9 RHEA:17177. Use existing CROT 1/(U² T) transfer "
        "coefficient at low total C8 occupation. Share the same "
        "carnitine, enzyme, product and local free CoA."
    )


# Borrow l06_c26 unit-scale low-load ACOX1, HSD17B4 and ACAA1 laws
# into medium chains. Count prosthetic FAD reoxidation by O2 in
# each complete ACOX1 event. No net use of soluble FAD.
c10 = cell.stock(px.peroxisome, "decanoyl_coa", U)
c8 = cell.stock(px.peroxisome, "octanoyl_coa", U)
early, c12_steps = turn(12, c12, c10)
late, c10_steps = turn(10, c10, c8)
parts: tuple[Component, ...] = (
    *early, *late,
    OctanoylHandoff(enzyme=active, octanoyl=c8, carnitine=carnitine, ester=ester, coa=px.coa),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (c10, c8, *c12_steps, *c10_steps)}
