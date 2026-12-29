"""RE-193715. The 24S-triol crosses into the matrix for CYP27A1.

Reactome R-HSA-193715, in the synthesis of bile acids via
24-hydroxycholesterol: 5beta-cholestan-3alpha,7alpha,24(S)-triol is
translocated from the cytosol to the mitochondrial matrix. The event
references PMID 12543708, which was not read for a rate here.

l06_akr1d1 makes that triol from the 24S branch and leaves it in the
cytosol with no consumer, while l06_cyp27a1 oxidizes the classical
3alpha,7alpha,12alpha-triol side chain in the matrix and collapses its
own delivery into the enzyme step. So the 24S branch stopped one step
short of the mitochondrion.

Here the triol is carried in and the same CYP27A1 oxidizes its side
chain through alcohol and aldehyde to the acid, which joins the
THCA-entry acid pool of l06_thca_entry. Another component sees the two
branches compete: one CYP27A1 pool, one FDXR and FDX1 relay and one
matrix NADPH and oxygen supply now serve both triols, so a 24S load
slows the classical side-chain oxidation and the bile acid output of
either branch answers to ferredoxin reduction.

Limits. The carrier is unnamed in the event, so the entry is one
effective first-order delivery with no protein, no counter-substrate
and no energy debit: unknown carrier, not zero flux. The three
oxidation steps reuse the l06_cyp27a1 law, and because that law
divides by its own three intermediates, the two branches compete only
through the shared enzyme and redox partners here, not through one
common site denominator. The acid is counted in the same pool as the
classical product, which merges the two bile acid series from that
point on. The 24S cohort starts empty in l06_akr1d1, so the default
cell is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_star import fdx1, fdxr, nadp, nadph, oxygen
from runs.contributions.l06_akr1d1 import reduced_24s as outside
from runs.contributions.l06_cyp27a1 import SideChainOxidation, active
from runs.contributions.l06_thca_entry import acid
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class TriolEntry(Component):
    source = (
        "R-HSA-193715 for the direction and the destination; no rate is "
        "taken from it. Assume 1/T first-order delivery, the scale "
        "l03_cpx used for coproporphyrinogen entry, so a unit cytosolic "
        "pool arrives within about one T. No carrier protein, no "
        "counter-substrate and no drive are debited."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    delivery = parameter(1 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=delivery * outside, publish_total=True)


inside, alcohol, aldehyde = (
    cell.stock(matrix, name, U) for name in (
        "matrix_5beta_cholestane_3alpha_7alpha_24s_triol",
        "cholestane_24s_25r_alcohol", "cholestane_24s_25r_aldehyde",
    )
)
parts: tuple[Component, ...] = (
    TriolEntry(outside=outside, inside=inside).named("l03_triol_24s_entry"),
    SideChainOxidation(enzyme=active, reductase=fdxr, carrier=fdx1, substrate=inside,
                       alcohol=alcohol, aldehyde=aldehyde, product=acid, gas=oxygen,
                       donor=nadph, spent=nadp).named("l03_cyp27a1_triol_24s"),
)
# The cytosolic triol is drawn only by this entry, and CYP27A1, the
# ferredoxin relay, matrix NADPH and oxygen keep their owners' policies.
# Illustrative: supply the 24S branch and compare the classical acid
# output with and without it.
start: dict[Stock, Quantity] = {inside: 0 * U, alcohol: 0 * U, aldehyde: 0 * U}
