"""PMID 10504300 ligand binding in osteoblast-lineage cell models.
Select ActRIIA with ALK2 in a responsive human surface cohort.
Include mature extracellular BMP6 dimers only. Other type II
combinations are possible. No inference of cell differentiation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_bmp7_acvr2a import (
    Access, BmpSevenRecruitment, SkaPairing, activated, adp_c, alk2, atp_c, free,
)
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BmpSixRecruitment(BmpSevenRecruitment):
    source = (
        "Similar binding profile in PMID 10504300 motivates matching "
        "BMP7 capture at unit inputs, 2 T escape and 1 T phosphorylation "
        "at unit ATP. Assume rapid release of marked ALK2."
    )


ligand, occupied, full = states = tuple(cell.stock(cytosol, name, U) for name in (
    "extracellular_bmp6_dimer", "surface_bmp6_acvr2a", "surface_bmp6_acvr2a_alk2",
))
parts: tuple[Component, ...] = (
    SkaPairing(first=free, second=ligand, pair=occupied).named("bmp6_acvr2a_capture"),
    BmpSixRecruitment(occupied=occupied, kinase=alk2, full=full, active=activated,
                      atp=atp_c, adp=adp_c),
    Access(pool=occupied).named("bmp6_acvr2a_choice"),
    Access(pool=full).named("bmp6_acvr2a_resolution"),
)
# Compare BMP7 assembly and SMAD5 marking with the same ALK2 input.
# One ligand per state, one ActRIIA pair in both surface states and
# two ALK2 while full. Each productive release transfers two phosphates.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
