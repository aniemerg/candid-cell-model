"""MYO1D holds aspartoacylase away from its substrate.

O94832 (UniProtKB 2026_04) MYO1D, unconventional myosin ID: cytoplasm,
perikaryon, dendrite, early endosome, cell cortex; GO:0019904 enables
protein domain specific binding (IPI, PMID:22284616); GO:0006897
involved_in endocytosis (IBA); function lead "unconventional myosin that
functions as actin-based motor protein with ATPase activity (by
similarity)". The IPI line is the one experimental molecular assertion in
the entry, and its partner is what this module follows: Benesh, Fleming,
Chiang, Carter and Tyska, Brain Res 2012; 1440:9-22,
doi:10.1016/j.brainres.2011.12.054 report that myosin-1d interacts and is
co-expressed with aspartoacylase in the developing nervous system. The
paper gives no interacting domain, no affinity and no functional
consequence of the interaction, which is why the complex below is a
plain reversible hold rather than an activation or a transport step.

What enters and leaves, and what responds. Aspartoacylase (ASPA, the
Canavan disease enzyme) hydrolyses N-acetyl-L-aspartate to L-aspartate and
acetate. The product enters the cytosolic `aspartate` pool declared by
runs.contributions.l01_aspg, which asparagine hydrolysis also feeds and
which the cell's aspartate users draw on, so this module adds a second
source to an existing shared quantity rather than a private one. The
enzyme is retained by the reaction and consumed by nothing; substrate and
both products are counted together. MYO1D then competes with the
substrate for the enzyme: an ASPA molecule held by MYO1D is not hydrolysing
anything, so raising MYO1D lowers aspartate production and leaves
N-acetylaspartate unspent, and releasing it restores both. That withholding
is the limiting-case reading of an interaction whose consequence is not
reported, and it is the first thing to revise if the contact turns out to
position the enzyme rather than occlude it.

Enzyme abundance and what the rates absorb. Active cytosolic ASPA is
modeled as an amount with one effective supply and one first-order loss,
because no ASPA transcript or Translation exists in this cell; that supply
absorbs transcription, translation and folding. The substrate pool has one
effective supply standing in for NAT8L synthesis from aspartate and
acetyl-CoA, which is not modeled; that is a boundary, not a claim that NAA
appears from nowhere, and it means this module does not close the
aspartate cycle. Acetate is declared as a product with no consumer, which
records the rest of its fate as unknown rather than as zero. Water is
implicit, as in the cell's other hydrolases.

Units and provenance. Measured, recorded and not converted: MYO1D 2.43e5
total copies per primary human hepatocyte (Niu et al., PMID:35579278, EV2
Tab3 row 2737, median of three) and MYO1D half-lives of 33.288 h and
33.9 h in non-dividing primary human hepatocytes (Mathieson et al.,
PMID:29449567, Data 2 row 2865, gene level). Neither is turned into U or T:
this cell has no hours-to-T mapping and no copies-per-U conversion, the
measurements are whole-cell and hepatocyte while the interaction is
neuronal, and the active cortical fraction is unresolved. They are used
only to justify a present rather than an absent MYO1D cohort at the 1 U
reference the cell's other cohorts use. Borrowed: the 1/(U T) encounter
and 2 T residence of l01_ska2, used for the hold. Assumed: the hydrolysis
turnover at 1/(U T), the cell's standard scale for a dilute enzyme acting
on a unit substrate, with no transfer of the published ASPA Km or kcat,
which are in mM and per-second units this cell cannot take without a
mapping; one ASPA per MYO1D; and all four supply and loss rates, matched
to a 4 T nominal lifetime so a supply pause is visible in one window.

Illustrative comparison, not a prediction. Vary MYO1D from zero to 1 U at
fixed ASPA and substrate supply and compare held enzyme, free enzyme,
cumulative hydrolysis extent, the aspartate pool and the unspent
substrate. Implemented and parse-checked only; not imported, compiled or
exercised in any run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l01_aspg import asp
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CargoHold(SkaPairing):
    source = (
        "PMID:22284616 reports the interaction and co-expression, with no "
        "domain, affinity, stoichiometry or consequence. Borrow the "
        "1/(U T) encounter and 2 T residence of l01_ska2, the values the "
        "cell's other scaffold contacts use, and assume one ASPA per "
        "MYO1D. The held state is a dead end: it carries no ATPase cycle "
        "and no movement, because the record supports neither for this "
        "pair, and both partners return whole on release."
    )


class Hydrolysis(Component):
    source = (
        "ASPA hydrolyses N-acetyl-L-aspartate to L-aspartate and acetate, "
        "the reaction whose loss causes Canavan disease. The enzyme is "
        "read and retained, substrate and both products are counted "
        "together, and water is implicit. The turnover is the cell's "
        "standard 1/(U T) dilute-enzyme scale, assumed: the published "
        "millimolar Km and per-second kcat are not transferred, because "
        "this cell has no mapping from those units, so this rate absorbs "
        "saturation, pH and any activator. Replaceable by a saturating "
        "form once a concentration scale exists."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(
        rate=turnover * enzyme * substrate,
        per_cycle=[spend(1, substrate), form(1, product), form(1, acetate)],
        publish_extent=True,
    )


myo1d = cell.stock(cytosol, "cortical_myo1d", U)
aspa = cell.stock(cytosol, "active_aspa", U)
naa = cell.stock(cytosol, "n_acetyl_aspartate", U)
acetate = cell.stock(cytosol, "cytosolic_acetate", U)
held = cell.stock(cytosol, "myo1d_aspa", U)
# Owned here: all five stocks above, one supply and one loss each for the
# two proteins, one effective supply for the substrate, and the two access
# policies these pools need because the hold and the losses spend them. The
# cytosolic aspartate pool keeps its declaration, starting amount and any
# policy in l01_aspg; this module only adds to it.
parts: tuple[Component, ...] = (
    Hydrolysis(enzyme=aspa, substrate=naa, product=asp,
               acetate=acetate).named("l12_aspa_naa_hydrolysis"),
    CargoHold(first=myo1d, second=aspa, pair=held).named("l12_myo1d_holds_aspa"),
    Access(pool=myo1d).named("l12_cortical_myo1d_access"),
    Access(pool=aspa).named("l12_active_aspa_access"),
    synthesis(myo1d, 0.25 * U / T,
              source="Assumed effective supply of cortical MYO1D; the measured hepatocyte "
                     "half-life is recorded in the module docstring and not converted."),
    degradation(myo1d, 0.25 / T, source="Assumed 4 T lifetime, not the measured 33.3 h."),
    synthesis(aspa, 0.25 * U / T,
              source="Assumed effective supply of active cytosolic ASPA, translation and folding."),
    degradation(aspa, 0.25 / T, source="Assumed first-order loss. The 4 T lifetime is not measured."),
    synthesis(naa, 0.25 * U / T,
              source="Effective N-acetylaspartate supply, standing in for unmodeled NAT8L."),
)
# One MYO1D across free and held; one ASPA across free and held, retained
# by every hydrolysis; substrate leaves as one aspartate and one acetate.
start: dict[Stock, Quantity] = {
    myo1d: 1 * U, aspa: 1 * U, naa: 1 * U, acetate: 0 * U, held: 0 * U,
}
