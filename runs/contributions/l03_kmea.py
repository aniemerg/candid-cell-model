"""GP-P30084-0006574. Methacrylyl-CoA that ECHS1 misses methacrylates lysines.

PMID 40056416 (Cell Rep 2025, abstract read; human cells, patient
fibroblasts and fly tissue) reports elevated lysine methacrylation
(Kmea) in cells and tissues lacking ECHS1 or HIBCH, the two enzymes
that clear the valine-pathway thioesters, with many proteins ectopically
modified. Mimicking Kmea on CH60 (HSPD1), FKBP4, BIP, LDHB or DHRS2
reproduced the mitochondrial morphology change, and lowering Kmea
partly rescued cells and fly eyes.

In this cell ACAD8 makes methacrylyl-CoA and ECHS1 hydrates it to
3-hydroxyisobutyryl-CoA (l03_acad8), which HIBCH then hydrolyses
(l03_hibch). The second, non-enzymatic fate of the free thioester was
missing. Here free methacrylyl-CoA reacts with a lysine of the HSPD1
ring of l02_hspe1, the CH60 of that paper, giving a methacrylated ring
and returning one CoA to the matrix pool.

Another component sees it through folding. A modified ring no longer
takes a client, so the imported OTC chains of l02_hspe1 fold more
slowly and less OTC reaches the citrulline step of l03_cps1, while
free matrix CoA rises. When ECHS1 or HIBCH activity is low the ester
pool stands higher and more rings are lost, which is the comparison
to run. The other named targets are left to their owners.

The modification is treated as complete loss of ring function, a
limiting case: the paper shows a mimic reproduces a cellular phenotype,
not that the chamber stops working. No eraser is reported, so the
modified ring is terminal here and is not degraded, which overstates
accumulation over long runs. N-acetylcysteine rescue acts on the
reactive ester and is not modeled. Methacrylyl groups are conserved:
each reaction moves one from the thioester onto a ring. Implemented,
not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_hspe1 import ring
from runs.contributions.l03_acad8 import methacrylyl
from runs.contributions.l03_pdk4 import coa
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class LysineMethacrylation(Component):
    source = (
        "PMID 40056416 for the modification and its substrate class; it "
        "gives no rate constant in these units. Assumed 0.01/(U T), one "
        "hundredth of the 1/(U T) ECHS1 hydration coefficient of "
        "l03_acad8, so hydration dominates while ECHS1 is present and "
        "the ester only reaches lysines when it accumulates. One "
        "reactive lysine per ring, with the other seven subunit sites "
        "and the other reported targets absorbed. No enzyme is "
        "involved, so no catalyst is read. Water and protons buffered."
    )
    ester: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    reactivity = parameter(0.01 / (U * T), nonnegative=True)
    modify = cycle(rate=reactivity * ester * protein,
                   per_cycle=[move(1, protein, modified), move(1, ester, free)],
                   publish_extent=True)


modified = cell.stock(matrix, "methacrylated_hspd1_ring", U)
parts: tuple[Component, ...] = (
    LysineMethacrylation(ester=methacrylyl, protein=ring, modified=modified,
                         free=coa).named("l03b_hspd1_lysine_methacrylation"),
)
# The ester, the ring and matrix CoA keep their owners' policies in
# l03_acad8, l02_hspe1 and l03_pdk4. Illustrative: supply isobutyryl-CoA
# and OTC precursor, then lower ECHS1 or HIBCH and compare folded OTC,
# citrulline and modified rings.
start: dict[Stock, Quantity] = {modified: 0 * U}
