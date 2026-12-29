"""UPF-Q9NY64-O75385. GLUT8 admits dietary trehalose, which raises
AMPK activity and through it ULK1 activation.

PMID 27922102 (Mayer et al. 2016, HepG2 and mouse hepatocytes, read
at PMC5138640): trehalose enters through SLC2A8. GLUT8-deficient
cells resist the trehalose-induced rise in AMPK phosphorylation and
autophagy, and AMPK knockdown abolishes the rise in ULK1 Ser317
phosphorylation. GLUT8 has no shown direct effect on ULK1.

Trehalose outside is the pulse of l10_treh, where trehalase competes
for it. Here GLUT8 carries it in and out, and the intracellular part
speeds rephosphorylation of resting AMPK a1b1g2. Active AMPK then
drives ULK1 in l09_ulk. At equal trehalose vary GLUT8 and compare
AMPK recovery and ULK1 activation. Trehalose is conserved here, since
the paper saw no cleavage in the hepatocyte. The reported inhibition
of hexose carriers and of mTORC1, which did not need GLUT8, is left
out. GLUT8 and trehalose start at zero, so the default cell is
unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_gamma1 import upstream as lkb1
from runs.contributions.l10_ampk import active, inactive
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_treh import trehalose as outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrehaloseUniport(Component):
    source = (
        "PMID 27922102 reports uptake of 10 to 12 nmol per 5e5 HepG2 "
        "cells per min at 100 mM trehalose and no KM. No conversion "
        "to 1/T is attempted. Assume transport far below saturation, "
        "equal in both directions, at 0.1/(U T)."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    transport = parameter(0.1 / (U * T), nonnegative=True)
    enter = cycle(rate=transport * carrier * outside,
                  per_cycle=[move(1, outside, inside)], publish_extent=True)
    leave = cycle(rate=transport * carrier * inside,
                  per_cycle=[move(1, inside, outside)], publish_extent=True)


class TrehaloseAMPKRecovery(Component):
    source = (
        "PMID 27922102 shows more AMPK Thr172 phosphate and does not "
        "name the kinase or the link from trehalose. Assume the shared "
        "LKB1-STRAD-MO25 pool carries it at 1/(U U T), as in "
        "l05_gamma1, with half effect at 10 U intracellular trehalose "
        "(10 mM on the 1 mM/U scale of l10_treh). The factor absorbs "
        "the unresolved starvation signal."
    )
    kinase: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    half = parameter(10 * U, within=(0.001, 1000))
    recover = cycle(rate=priming * kinase * resting * atp * sugar / (half + sugar),
                    per_cycle=[move(1, resting, active), move(1, atp, adp)], publish_extent=True)


# Resting AMPK keeps its policy in l03_adipor1, active AMPK in l10_ampk.
carrier = cell.stock(cytosol, "surface_glut8", U)
inside = cell.stock(cytosol, "trehalose_inside", U)
parts: tuple[Component, ...] = (
    TrehaloseUniport(carrier=carrier, outside=outside, inside=inside).named("l09_glut8_trehalose_uniport"),
    TrehaloseAMPKRecovery(kinase=lkb1, sugar=inside, resting=inactive, active=active,
                          atp=atp_c, adp=adp_c).named("l09_trehalose_ampk_recovery"),
    synthesis(carrier, 0 * U / T, source="Optional surface GLUT8. No Translation makes it."),
    degradation(carrier, 0.1 / T, source="Borrow the 10 T surface lifetime of l08_glut9."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, inside: 0 * U}
