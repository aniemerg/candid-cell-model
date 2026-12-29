"""R-HSA-9026777. GSTM4 puts glutathione on the maresin epoxide, and
what becomes scarce is the glutathione the same pathway needs to make
the epoxide in the first place.

The substrate is already here: l10_alox12_maresin forms 13S,14S-epoxy
maresin from 14S-HpDHA with ALOX12, and lets it go two ways, to maresin
2 through the EPHX2 hydrolase and to the non-enzymatic opened isomers.
This adds the third fate, the conjugation that starts the maresin
conjugate series, and it takes the epoxide from that same pool under the
policy that module owns, so the two existing branches see less substrate
as soon as this one runs.

Which free partner becomes limiting. Glutathione, and the point is that
the same pathway already spends it: in l10_alox12_maresin the GPX1
reduction of 14S-HpDHA to the alcohol consumes reduced glutathione from
the cytosolic pool l06_cth owns, which carries one allocation policy for
every component that draws on it. So this conjugation competes for
glutathione with the peroxide reduction upstream of its own substrate,
and with every other glutathione-dependent reaction in the cell. One
glutathione leaves the free pool per conjugate formed, and it is not
returned: unlike the GPX1 route it does not become GSSG for reduction,
it leaves as part of the product.

The enzyme and its form. Dalli, Serhan and colleagues identified the
human enzymes of this step in macrophages (PMID 27791009, with PMID
26881986 and PMID 25324525 for the pathway and the structures); the
event names the GSTM4 dimer, and GST mu-class enzymes are homodimers
with two sites. One U here is one dimer, and one turnover is counted per
dimer rather than per site, which is the accounting choice to revisit if
site occupancy matters. LTC4S is the other enzyme reported for this
conjugation in that work; only the one the event names is built, and
nothing here claims which dominates.

Boundaries. MCTR1 is terminal in this cell: the GGT step to MCTR2 and
the dipeptidase step to MCTR3 are separate events left to their own
authors, so the product accumulates rather than being carried on, and
no receptor or resolution outcome is modeled. Every rate is assumed; the
cited work establishes the enzymes and the chemistry, not a turnover
number in these units. Water and protons buffered.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_cth import gsh
from runs.contributions.l10_alox12_maresin import epoxide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MaresinConjugation(Component):
    source = (
        "R-HSA-9026777 with PMID 27791009: in human macrophages the "
        "GSTM4 dimer, and also LTC4S, transfer glutathione to "
        "13S,14S-epoxy-DHA to give MCTR1. Measured there: the enzymes "
        "and the chemistry. Assumed: all of the kinetics. The house "
        "1/(U T) at unit dimer and unit epoxide with a 1 U glutathione "
        "midpoint, the same midpoint the other conjugation and cofactor "
        "terms in this cell use; the denominator cannot vanish. The "
        "enzyme is read and retained rather than occupied, so no "
        "enzyme-substrate complex is counted and the two sites of the "
        "dimer are not resolved: what that absorbs is site occupancy and "
        "any cooperativity between them. One epoxide and one glutathione "
        "spent per conjugate, with the glutathione leaving the free pool "
        "for good rather than returning as GSSG."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    conjugate_epoxide = cycle(
        rate=activity * enzyme * substrate * thiol / (half + thiol),
        per_cycle=[spend(1, substrate), spend(1, thiol), form(1, conjugate)],
        publish_extent=True,
    )


# Declared and owned here: the GSTM4 dimer, with its one supply and one
# loss, and the conjugate. The epoxide keeps its owner
# (l10_alox12_maresin), with the policy for everything drawing on it, and
# the reduced glutathione l06_cth, whose policy sits with l01_sqor. Each
# pool declared here has one component drawing on it, so neither needs a
# policy of its own.
enzyme, product = states = tuple(cell.stock(cytosol, name, U) for name in (
    "active_gstm4_dimer", "mctr1_glutathionyl_maresin",
))
parts: tuple[Component, ...] = (
    MaresinConjugation(enzyme=enzyme, substrate=epoxide, thiol=gsh, conjugate=product,
                       ).named("l05b_gstm4_mctr1_conjugation"),
    synthesis(enzyme, 0.05 * U / T, source=(
        "Unknown, not zero: no GSTM4 abundance was supplied for this cell "
        "type. A synthetic supply balancing 1 U dimer against the loss "
        "below, the reference the other cytosolic transferases here use. "
        "It absorbs transcription, translation and dimerization."
    )),
    degradation(enzyme, 0.05 / T, source=(
        "Assume a 20 T mean lifetime, slow against the conjugation, as "
        "for the other soluble transferases in this cell."
    )),
)
# Reference abundance, not a measurement. Compare the dimer present or
# absent after a 14S-HpDHA pulse: with it, the epoxide is divided three
# ways instead of two, less maresin 2 is formed, and the glutathione
# spent here is glutathione the GPX1 step upstream does not get.
start: dict[Stock, Quantity] = {enzyme: 1 * U, product: 0 * U}
