"""Reverse carnitine cycle: matrix CPT2 esterifies stalled C16
beta-oxidation intermediates and SLC25A20 exports them (R-HSA-9971094,
Reactome human release 99, "SLC25A20 exports excess acyl-CAR").

The Reactome reaction itself is Acyl-CAR[matrix] + CAR[IMS] ->
Acyl-CAR[IMS] + CAR[matrix], and its Acyl-CAR DefinedSet (R-ALL-9971097)
holds only acetyl-, C12- and palmitoylcarnitine, which l08_cact_c2,
l08_cact_c12 and l08_cact_reverse already exchange with this same
carrier. Deepen instead the distinct step its own evidence reports:
partially purified rat liver CPT2 converts 3-hydroxypalmitoyl-CoA to
3-hydroxypalmitoylcarnitine (confirmed by FAB-MS), and purified CPT2
also accepts the 3-oxo and the 2,3-unsaturated C16 ester, so the matrix
can esterify intermediates it cannot oxidise and ship them out
(Ventura, Ruiter, IJlst, Almeida, Wanders 1998, Eur J Biochem,
PMID 9654057 -- the first literature reference on the Reactome event).

Measured, rat, purified CPT2 (PMID 9654057): apparent K0.5 for
3-hydroxypalmitoyl-CoA 20 +/- 6 uM, the lowest of all CoA esters tested,
and for 3-oxopalmitoyl-CoA 65 +/- 17 uM, the highest. Apparent Vmax for
the 3-oxo, saturated and 3-hydroxy esters are of the same order of
magnitude; the 2,3-unsaturated ester is the poorest substrate.
Borrowed, rat, recombinant CPT2 (PMID 8598540, already cited in
l03_cpt2_reverse): palmitoyl-CoA apparent Km 34 uM and carnitine
apparent Km 950 uM. All four numbers are rat enzyme carried across to
the human matrix pool; the human counterpart is only qualitative --
permeabilised human skin fibroblasts show CPT2 active across the
saturated even-chain acyl-CoA esters, most with C12-CoA
(Schaefer, Pourfarzam, Bartlett, Jackson, Turnbull 1997, J Neurol
Neurosurg Psychiatry, PMID 9048718, the event's second reference).
Micromolar values convert at the cell's 1 mM/U scale, the same scale
l03_bbox1 uses for the CPT1B carnitine Km.

What changes over time: the matrix 3S-hydroxy and 3-oxo C16 CoA esters
resolved in l03_long_chain and the trans-2-C16 ester from l03_slc25a20
drain into three new carnitine esters, which SLC25A20 then trades out
against cytosolic carnitine. Source and destination move oppositely in
both currencies at once -- the matrix loses acyl-carnitine and gains
free carnitine, the cytosolic (IMS-equivalent) face gains acyl-carnitine
and loses free carnitine.

What another component sees: every transfer returns one free CoA to the
shared matrix CoA pool (l03_pdk4 through l03_bbox1, which also feeds PDC
and HADHB thiolysis), and every exchange delivers one carnitine into the
matrix pool that matrix CPT2 and CRAT (l07_crat) draw on, so the carrier
recycled inward is immediately re-usable. Against that, the two
intermediates are the substrates of HADHA oxidation and HADHB thiolysis
in l03_long_chain, so what leaves as ester is C16 carbon, NADH and
acetyl-CoA that the oxidation chain no longer makes.

Conditional on cell state rather than on a switch: the three branches
share one CPT2 occupancy denominator with palmitoyl-CoA, so an
intermediate only takes a meaningful share of the enzyme once it
accumulates relative to the saturated ester -- the state Ventura
produced with malonyl-CoA and Schaefer saw in CPT deficiency. Reactome's
own summation says the transport step is "completely dependent on the
concentration gradient of substrates", so each species is given both
directions of the exchange, as in l08_cact_c2.

What the fixed values absorb. The one Vmax, 1/T per U of CPT2, is the
dilute l03_cpt2_reverse reference rewritten in saturable form: above
K0.5 it reproduces that module's rate at unit pools, and it absorbs
every unmeasured human turnover number. The 0.2 factor on the
2,3-unsaturated branch is assumed; PMID 9654057 names that ester the
poorest substrate but the abstract gives no Vmax ratio, so the factor
stands in for it. Its K0.5 is assumed at 0.065 U, the largest value the
paper reports among the esters studied, as an upper bound. The exchange
coefficient is l08_cact_reverse's, assumed equal for all three esters at
low occupancy. Outer-membrane transit is taken as fast, so the cytosolic
pools stand for the intermediembrane space, following l03_bbox1.
Zero starting amounts mean none of these esters is present at the start
of the pulse, not that the amount is unknown.

Not modelled here: the last leg Ventura infers, export out of the cell.
l08_octn2 carries SLC22A5 only as apical renal uptake, so the cytosolic
esters are terminal pools. The event's own abundance evidence --
SLC25A20 half-life 489.8 and 527.3 h in two replicates of non-dividing
primary human hepatocytes (Mathieson et al. 2018, PMID 29449567, Data 2
row 4401, gene-level) -- is about 0.00023/T under the 10 min/T mapping
l03_cpt2_reverse uses locally, far slower than the 0.05/T placeholder
l03_slc25a20 assumes for the carrier. That owner keeps its value here;
the measurement is recorded as the replaceable refinement.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import acyl_m, carnitine, carrier, coa, cpt2, inner
from runs.contributions.l03_long_chain import hydroxyacyl, oxoacyl
from runs.contributions.l03_slc25a20 import enoyl
from runs.contributions.l08_cact_reverse import EsterReturn
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class IntermediateEsterification(Component):
    """One CPT2 cohort shared by the three stalled C16 esters.

    Competitive occupancy over the four acyl-CoA substrates the source
    measured, each weighted by its own K0.5. The denominator is at least
    one and the carnitine term divides by at least 0.95 U, so neither
    can be emptied. The catalyst is read, never spent.
    """

    source = (
        "PMID 9654057 purified rat liver CPT2 K0.5 20 uM (3-hydroxy-C16) "
        "and 65 uM (3-oxo-C16); PMID 8598540 recombinant rat CPT2 Km "
        "34 uM (palmitoyl-CoA) and 950 uM (carnitine). Converted at "
        "1 mM/U. Vmax set to the l03_cpt2_reverse dilute rate at unit "
        "pools; equal for the three esters of comparable Vmax, scaled "
        "down by an assumed factor for the 2,3-unsaturated one."
    )
    enzyme: Stock = reads_amount(U)
    carnitine: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    oxo: Stock = reads_amount(U)
    unsaturated: Stock = reads_amount(U)
    saturated: Stock = reads_amount(U)
    hydroxy_ester: Stock = reads_amount(U)
    oxo_ester: Stock = reads_amount(U)
    unsaturated_ester: Stock = reads_amount(U)
    # Measured on rat enzyme, in U at 1 mM/U.
    hydroxy_half = parameter(0.020 * U, within=(0.0001, 100))
    oxo_half = parameter(0.065 * U, within=(0.0001, 100))
    saturated_half = parameter(0.034 * U, within=(0.0001, 100))
    # Assumed at the largest K0.5 the source reports, as an upper bound.
    unsaturated_half = parameter(0.065 * U, within=(0.0001, 100))
    carnitine_half = parameter(0.950 * U, within=(0.001, 1000))
    vmax = parameter(1 / T, nonnegative=True)
    # Assumed stand-in for the unreported Vmax of the poorest substrate.
    unsaturated_fraction = parameter(0.2, within=(0, 1))
    _occupied = (
        1
        + hydroxy / hydroxy_half
        + oxo / oxo_half
        + unsaturated / unsaturated_half
        + saturated / saturated_half
    )
    _available = vmax * enzyme * carnitine / (carnitine_half + carnitine) / _occupied
    esterify_hydroxy = cycle(
        rate=_available * hydroxy / hydroxy_half,
        per_cycle=[spend(1, hydroxy), spend(1, carnitine), form(1, hydroxy_ester), form(1, free)],
        publish_extent=True,
    )
    esterify_oxo = cycle(
        rate=_available * oxo / oxo_half,
        per_cycle=[spend(1, oxo), spend(1, carnitine), form(1, oxo_ester), form(1, free)],
        publish_extent=True,
    )
    esterify_unsaturated = cycle(
        rate=_available * unsaturated_fraction * unsaturated / unsaturated_half,
        per_cycle=[spend(1, unsaturated), spend(1, carnitine),
                   form(1, unsaturated_ester), form(1, free)],
        publish_extent=True,
    )


# Named for the intermediate, not the parent chain: 3S-hydroxy and 3-oxo
# match the l03_long_chain CoA pools they come from, and trans-2 the
# l03_slc25a20 enoyl pool. cis-7-C16 esters are a different species and
# belong to l03_n9_c16_cpt.
hydroxy_m = cell.stock(matrix, "hydroxy_c16_carnitine_3s", U)
hydroxy_c = cell.stock(cytosol, "hydroxy_c16_carnitine_3s", U)
oxo_m = cell.stock(matrix, "oxo_c16_carnitine_3", U)
oxo_c = cell.stock(cytosol, "oxo_c16_carnitine_3", U)
trans_m = cell.stock(matrix, "trans_2_hexadecenoylcarnitine", U)
trans_c = cell.stock(cytosol, "trans_2_hexadecenoylcarnitine", U)

transfer = IntermediateEsterification(
    enzyme=cpt2, carnitine=inner, free=coa,
    hydroxy=hydroxyacyl[16], oxo=oxoacyl[16], unsaturated=enoyl, saturated=acyl_m,
    hydroxy_ester=hydroxy_m, oxo_ester=oxo_m, unsaturated_ester=trans_m,
).named("l08_cpt2_intermediate_esterification")

parts: tuple[Component, ...] = (transfer,)
for label, ester_m, ester_c in (
    ("hydroxy_c16", hydroxy_m, hydroxy_c),
    ("oxo_c16", oxo_m, oxo_c),
    ("trans_c16", trans_m, trans_c),
):
    parts += (
        # Export: one ester out against one cytosolic carnitine in.
        EsterReturn(active=carrier, outer=carnitine, matrix=inner,
                    acyl_c=ester_c, acyl_m=ester_m).named(f"l08_{label}_carnitine_exit"),
        # The same carrier running down the opposite gradient.
        EsterReturn(active=carrier, outer=inner, matrix=carnitine,
                    acyl_c=ester_m, acyl_m=ester_c).named(f"l08_{label}_carnitine_entry"),
        Access(pool=ester_m).named(f"l08_matrix_{label}_carnitine_access"),
        Access(pool=ester_c).named(f"l08_cytosolic_{label}_carnitine_access"),
    )

# Compare HADHA/HADHB throughput and matrix free CoA with the three
# esterification branches at their measured K0.5 against zero Vmax, at
# the same C16 input. Each turn moves one C16 equivalent from a matrix
# CoA thioester to a cytosolic carnitine ester, returns one CoA to the
# matrix and keeps the carnitine count across both faces.
start: dict[Stock, Quantity] = {
    hydroxy_m: 0 * U, hydroxy_c: 0 * U, oxo_m: 0 * U, oxo_c: 0 * U,
    trans_m: 0 * U, trans_c: 0 * U,
}
