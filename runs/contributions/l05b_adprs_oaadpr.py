"""R-HSA-5696049 led here. The ADPRM step it names is already in the
cell (l05_adprm), so this supplies the substrate that limits it.

The event asks what incoming substrate, partner or regulator limits
ADPRM's hydrolysis of ADP-ribose to AMP and ribose 5-phosphate. In this
cell the answer was: nothing, because l05_adprm hydrolyzes "an
explicitly supplied, free cytosolic ADP-ribose pulse" with no producer,
and its own reference (PMID 25692488, Q3LIE5) is already implemented
there with the measured specific activity beside it. Rather than
repeat that reaction, this module gives the pool a cytosolic source,
and the source carries its own regulator.

Measured. Ono, Kasamatsu, Oka and Moss 2006, PNAS 103:16687-91, PMID
17075046, PMC1636516, recombinant human enzyme: ARH3 (ADP-ribosyl
acceptor hydrolase 3, gene ADPRS, also ADPRHL2, UniProt Q9NX46)
hydrolyzes O-acetyl-ADP-ribose to ADP-ribose in a time- and
Mg(2+)-dependent reaction, at 250-fold the rate seen with ARH1. The
substrate is the Sir2-family product: sirtuins transfer the acetyl group
from their protein substrate onto ADP-ribose, so every sirtuin turnover
leaves one O-acetyl-ADP-ribose to be dealt with. MACROD1, MACROD2 and
TARG1 also carry this activity; one owner is chosen here and the
division between them is not resolved.

What changes over time, and what another component sees. The substrate
pool is the cytosolic O-acetyl-ADP-ribose that l12_bex4 forms when
SIRT2 deacetylates the tubulin K40 lattice, consuming NAD+ and leaving
nicotinamide. Until now nothing consumed it. This step turns it into
free cytosolic ADP-ribose, which ADPRM (l05_adprm) splits into the
shared cytosolic AMP pool (l05_dtd1, the signal its note sends on to
AMPK) and ribose 5-phosphate, and into acetate, which joins the
cytosolic pool l06_acy1 owns. So the whole chain from a deacetylation
event to an adenylate signal is now connected: with no SIRT2 cohort, or
with BEX4 sequestering it, there is no O-acetyl-ADP-ribose, no
ADP-ribose, and no AMP from this route. The step is also conditional on
cytosolic free magnesium (l07_slc41a1), which is read as a cofactor and
never consumed.

Boundaries. This is the cytosolic arm. The matrix arm in l01_macrod1
removes protein-linked ADP-ribose and splits it with NUDT9 in its own
compartment, and that module says explicitly that it leaves the
cytosolic ADPRM substrate alone; nothing here touches it. Nuclear
H4-derived acetyl-ADP-ribose (l07_sirt1) stays in its own pool: no
transport between the nuclear, matrix and cytosolic ADP-ribose species
is asserted. Water buffered.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_adprm import adpr
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l07_slc41a1 import mg_in
from runs.contributions.l12_bex4 import acetyl_adpr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcetylAdpRiboseDeacetylation(Component):
    source = (
        "PMID 17075046, recombinant human ARH3 on O-acetyl-ADP-ribose: "
        "measured, the hydrolysis to ADP-ribose and its Mg(2+) "
        "dependence; measured, 250-fold the ARH1 rate, which gives no "
        "figure in U and T. Borrowed: 1/(U T), the unit-enzyme single "
        "step used for the matrix ADP-ribose reactions in l01_macrod1, "
        "so the cytosolic and matrix arms of this metabolite run on one "
        "scale. Assumed: a 1 U half-saturation for free magnesium, the "
        "house midpoint used for cofactor and occupancy terms elsewhere; "
        "U is arbitrary, so no millimolar figure is claimed, and the "
        "measured dependence is not a measured midpoint. The denominator "
        "cannot vanish: half is 1 U. The cofactor is read, not spent, "
        "which is why no magnesium leaves the pool per turnover, and the "
        "enzyme is read and retained rather than occupied, so no "
        "enzyme-substrate complex is counted; metal loading and release "
        "sit inside the gate. One acetate and one ADP-ribose per "
        "O-acetyl-ADP-ribose, so the adenine, ribose and acetyl counts "
        "close across this step."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=turnover * enzyme * substrate * cofactor / (half + cofactor),
        per_cycle=[spend(1, substrate), form(1, sugar), form(1, acid)],
        publish_extent=True,
    )


# Declared and owned here, with this module as the one owner of its
# supply and its loss: no ADPRS message or translation is modeled. The
# substrate keeps its owner (l12_bex4), the ADP-ribose pool l05_adprm,
# the acetate pool l06_acy1 and cytosolic magnesium l07_slc41a1. This is
# the only component that draws on the O-acetyl-ADP-ribose pool, and the
# magnesium is only read, so no policy is added to another module's
# stock.
active = cell.stock(cytosol, "active_adprs", U)
parts: tuple[Component, ...] = (
    AcetylAdpRiboseDeacetylation(
        enzyme=active, substrate=acetyl_adpr, cofactor=mg_in, sugar=adpr, acid=acetate,
    ).named("l05b_adprs_oaadpr_hydrolysis"),
    synthesis(active, 0.05 * U / T, source=(
        "Unknown, not zero: no ADPRS abundance is asserted. A synthetic "
        "supply balancing 1 U against the loss below, matching the choice "
        "l01_macrod1 made for the matrix enzymes of the same metabolite. "
        "It absorbs transcription, translation and maturation, none of "
        "them modeled."
    )),
    degradation(active, 0.05 / T, source=(
        "Assume slow retirement over 20 T, as for the l01_macrod1 "
        "enzymes, so supply and loss balance at the 1 U reference."
    )),
)
# Reference abundance, not a measurement. The route only carries material
# once SIRT2 in l12_bex4 has made O-acetyl-ADP-ribose; compare with and
# without the BEX4 cohort, or with the magnesium pool empty, to separate
# substrate supply from the cofactor requirement.
start: dict[Stock, Quantity] = {active: 1 * U}
