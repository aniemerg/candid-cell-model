"""MAR00537 RHEA:37464 in a GPAT2-positive cohort only.

Compare FADS1 product use by LPCAT3 and new mitochondrial PA delivery
to PRELI at matched glycerol 3-P. Each LPA has one arachidonate and
each completed diarachidonoyl PA here has two. Count one free CoA
per acyl transfer before the second product joins mixed outer PA.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_fads1 import acyl
from runs.contributions.l01_gpcpd1 import glycerol3p
from runs.contributions.l01_naa80 import coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gpat4 import GlycerolAcylation
from runs.contributions.l12_rmdn3 import outer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArachidonateEntry(GlycerolAcylation):
    source = (
        "Q6NUI2. PMID 22905194 mammalian GPAT2 in CHO-K1 cells "
        "increased both GPAT and AGPAT activities with arachidonoyl-CoA. "
        "Borrow substrate choice for human outer membrane sites. "
        "Assume dilute GPAT4 coefficient 1/(U² T) on cytosolic face."
    )


class CoupledAcylation(GlycerolAcylation):
    source = (
        "PMID 22905194. Use GPAT2-associated AGPAT activity as an "
        "effective second step. Assume constant associated activity "
        "per GPAT2 site and same coefficient as entry. This does not "
        "establish a second catalytic site. Isolate C20:4 donor loading."
    )


active = cell.stock(cytosol, "outer_mitochondrial_gpat2", U)
lpa = cell.stock(cytosol, "outer_mitochondrial_1_arachidonoyl_lpa", U)
parts: tuple[Component, ...] = (
    ArachidonateEntry(active=active, donor=acyl, acceptor=glycerol3p, product=lpa, released=coa),
    # One policy for outer mitochondrial LPA, spent by the lumped step
    # below and by the named AGPAT5 of l06_agpat5.
    Access(pool=lpa).named("outer_mitochondrial_lpa_access"),
    CoupledAcylation(active=active, donor=acyl, acceptor=lpa, product=outer, released=coa),
    synthesis(active, 0 * U / T, source="Tissue-restricted active pulse only."),
    degradation(active, 0.05 / T, source="Borrow GPAT4 20 T lifetime as an estimate."),
)
start: dict[Stock, Quantity] = {active: 0 * U, lpa: 0 * U}
