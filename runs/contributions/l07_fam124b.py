"""R-HSA-9944450. Conditional soluble assembly in a developmental cohort.

PMIDs 20453063 and 23285124 support CHD7–CHD8 association, direct
FAM124B–CHD8 fragment binding and FAM124B coassociation with CHD7.
Use CHD8 as the bridge. Assume a 1:1:1 ternary state and one assembly
order. No independent FAM124B–CHD7 contact or catalytic effect inferred.

Compare equal CHD7 and CHD8 pulses with and without FAM124B. While in
this soluble complex both motors are unavailable for independent linker
capture. Follow CHD7 opening and CHD8 occupancy of NKD2. Include the
binary and ternary states in CHD8 and FAM124B totals and only ternary
in CHD7. Function of the complex itself remains unknown.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_chd7 import motor
from runs.contributions.l07_chd8 import chd8
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class FamAssociation(BAF45Binding):
    source = "Assume matched 1/(U T) association and 0.5/T dissociation as for competing linker capture."


fam = cell.stock(nucleus, "free_fam124b", U)
binary = cell.stock(nucleus, "fam124b_chd8", U)
ternary = cell.stock(nucleus, "fam124b_chd8_chd7", U)
parts: tuple[Component, ...] = (
    synthesis(fam, 0 * U / T, source="Conditional FAM124B input."),
    degradation(fam, 0.1 / T, source="Borrow CHD8 free lifetime."),
    RemodelerAccess(pool=fam).named("fam124b_access"),
    RemodelerAccess(pool=binary).named("fam124b_chd8_access"),
    FamAssociation(scaffold=chd8, partner=fam, assembled=binary).named("fam124b_chd8_bind"),
    FamAssociation(scaffold=binary, partner=motor, assembled=ternary).named("fam124b_chd7_capture"),
)
start: dict[Stock, Quantity] = {fam: 0 * U, binary: 0 * U, ternary: 0 * U}
