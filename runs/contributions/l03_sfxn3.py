"""Q9BWM7 RHEA:35031 PMID 30442778. Follow inward transport
during the SFXN1 serine pulse. Assume rapid outer membrane access.
Ion coupling is unresolved. No alanine activity assigned to SFXN3.
SHMT2 and SARS2 compete for the same delivered molecules.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l07_shmt2 import serine, cytosolic
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SerineImport(Component):
    source = (
        "Borrow SFXN1 reconstitution scale 170 micromolar at assumed "
        "1 mM/U as in l03_pus1_ser. Assume the same maximal 1/T "
        "carrier throughput, without isoform-specific calibration."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    half = parameter(0.17 * U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    enter = flow(source=outside, target=inside,
                 rate=turnover * carrier * outside / (half + outside), publish_total=True)


active = cell.stock(matrix, "inner_membrane_sfxn3", U)
# PMID 29449567 nondividing hepatocytes Data 2 row 4331, mean
# 74.148 and 70.806 h. Use the l03_acsf2 local 10 min/T mapping.
loss = 0.693147 / (72.477 * 6 * T)
parts: tuple[Component, ...] = (
    SerineImport(carrier=active, outside=cytosolic, inside=serine),
    synthesis(active, loss * (0.5 * U), source="Assume half-unit coexpression."),
    degradation(active, loss, source="Hepatocyte SFXN3 turnover proxy above."),
)
# Vary SFXN3 during alanine competition at SFXN1. Sum the two
# import totals before subtracting charging and net SHMT2 use.
start: dict[Stock, Quantity] = {active: 0.5 * U}
