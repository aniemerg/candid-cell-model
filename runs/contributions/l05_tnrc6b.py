"""Q9UPQ9, PMID 19383768 supports human AGO2 binding and
translational silencing by TNRC6B. Apply to the existing miR-200c
NOTCH1 substrate (R-HSA-1912363). Assume one available effector
per loaded Argonaute with mutually exclusive TNRC6B and TNRC6C.
Do not assign a condensate requirement or a paralog preference.

At matched miR-200c and limiting TNRC6C vary TNRC6B and compare
NOTCH1 delivery with AGO2 availability for CDH11. Count a message,
one loaded AGO2 and one TNRC6B in each new occupied unit. Release
both factors on escape or shortening. Engaged 80S finish normally.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l05_notch_mir200c as target
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlternateEffector(target.NotchCapture):
    source = "Borrow TNRC6C 1 T unit capture and release and 0.25/T shortening."


factor = cell.stock(cytosol, "available_tnrc6b", U)
held = cell.stock(cytosol, "notch1_mir200c_ago2_tnrc6b", U)
parts: tuple[Component, ...] = (
    AlternateEffector(bound=held, loaded=target.loaded, message=target.message,
                      effector=factor, inactive=target.inactive),
    Access(pool=factor).named("tnrc6b_access"),
    synthesis(factor, 0 * U / T, source="Optional cytosolic TNRC6B supply."),
    degradation(factor, 0.1 / T, source="Assume 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, held: 0 * U}
