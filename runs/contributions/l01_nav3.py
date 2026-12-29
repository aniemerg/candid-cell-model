"""Transient NAV3 protection of a terminal tubulin footprint.

Q8IVL0, PMID 25678558 reports microtubule tip localization together
with EB1 and stabilization in human epithelial cells. Model this
as temporary shielding of one terminal dimer from lattice turnover.
Supply only an availability count of growing ends already included
in the polymer stock. Colocalization alone does not imply direct
EB1 capture. No extra polymer growth or altered dimer chemistry.

At fixed existing plus ends and polymer vary NAV3 and compare return
of soluble dimers for IFT74 loading. Count the occupied cohort once
toward NAV3, ends and polymer. Keep plus ends separate from CAMSAP
minus-end opportunities.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_camsap1 import MovingMinusEnd
from runs.contributions.l06_ift74 import polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlusEndProtection(MovingMinusEnd):
    source = (
        "Transfer only reversible occupancy arithmetic to plus ends. "
        "Assume 1/(U² T) capture and 1 T residence as for CAMSAP1, "
        "with no change to growth while the terminal label moves."
    )


end = cell.stock(cytosol, "available_growing_plus_ends", U)
tracker = cell.stock(cytosol, "mobile_nav3", U)
held = cell.stock(cytosol, "nav3_terminal_dimer", U)
parts: tuple[Component, ...] = (
    PlusEndProtection(vacancy=end, lattice=polymer, tracker=tracker, occupied=held),
)
start: dict[Stock, Quantity] = {end: 0 * U, tracker: 0 * U, held: 0 * U}
