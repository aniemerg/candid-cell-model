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

Free ASPA hydrolyses shared cytosolic N-acetylaspartate through l12_aspa.
NAT8L supplies that pool in l03_nat8l and l03_aspnat. MYO1D reversibly
withholds ASPA, and holding the enzyme inactive is an assumed limiting
case of the measured contact. The aspartate and acetate products enter
their shared cytosolic pools.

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
and 2 T residence of l01_ska2, used for the hold. Assume one ASPA per
MYO1D and a 4 T nominal lifetime of free MYO1D. ASPA retains the abundance,
turnover and substrate-inhibition response of l12_aspa.

Vary MYO1D from zero to 1 U at fixed ASPA supply and NAA input. Compare
held enzyme, free enzyme, hydrolysis and residual NAA. To reproduce the
earlier illustrative dilute-ligand experiment, replace l12_aspa.reaction
with dilute_hydrolysis. buffered_naa_supply is available for that
comparison with explicit NAT8L input disabled.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l01_aspg import asp
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_aspa import active as aspa, acetate, naa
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
held = cell.stock(cytosol, "myo1d_aspa", U)
dilute_hydrolysis = Hydrolysis(
    enzyme=aspa, substrate=naa, product=asp, acetate=acetate,
).named("l12_aspa_naa_hydrolysis")
buffered_naa_supply = synthesis(
    naa, 0.25 * U / T, source="Effective N-acetylaspartate input for the buffered comparison.",
)

parts: tuple[Component, ...] = (
    CargoHold(first=myo1d, second=aspa, pair=held).named("l12_myo1d_holds_aspa"),
    Access(pool=myo1d).named("l12_cortical_myo1d_access"),
    synthesis(myo1d, 0.25 * U / T,
              source="Assumed effective supply of cortical MYO1D; the measured hepatocyte "
                     "half-life is recorded in the module docstring and not converted."),
    degradation(myo1d, 0.25 / T, source="Assumed 4 T lifetime, not the measured 33.3 h."),
)
start: dict[Stock, Quantity] = {myo1d: 1 * U, held: 0 * U}
