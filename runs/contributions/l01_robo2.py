"""Podocyte pulse at fixed activated FYN. Compare Arp2/3 recruitment
at matched NCK1 and varying SLIT2. Both receptor complexes retain
ligand. Only the bridged complex holds one NCK1 and one existing
phosphorylated nephrin motif. Six motif equivalents per NPHS1 dimer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_robo1 import ligand
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nephrin import bound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RoboTwoContact(SkaPairing):
    source = (
        "Q9HCK4 PMID 22840396 kidney complex and Nck1 binding, "
        "SLIT2-dependent reduction in nephrin-driven actin assembly. "
        "Assume ligand first and complete exclusion of N-WASP while "
        "bridged. Borrow ROBO1 1/(U T) association and 0.5/T escape "
        "for both steps. No NCK2 interaction assumed."
    )


free, occupied, bridged = (cell.stock(cytosol, name, U) for name in
    ("surface_robo2", "slit2_robo2", "slit2_robo2_nck1_nphs1_py"))
parts: tuple[Component, ...] = (
    RoboTwoContact(first=free, second=ligand, pair=occupied).named("robo2_slit"),
    RoboTwoContact(first=occupied, second=bound, pair=bridged).named("robo2_nephrin"),
    Access(pool=occupied).named("robo2_occupied_access"),
    Access(pool=bound).named("nephrin_nck1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, occupied, bridged)}
