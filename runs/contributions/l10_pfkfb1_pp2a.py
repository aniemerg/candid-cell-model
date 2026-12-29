"""Xylulose 5-phosphate-activated PP2A removes the PKA mark from liver PFKFB1.

Reactome R-HSA-163750, cytosol, with PMID 12721358 as commentary.
PMID 7592845, enzyme purified to homogeneity from livers of
glucose-loaded rats: a heterotrimeric type 2A phosphatase with A, C
and a 52 kDa B subunit dephosphorylates the bifunctional enzyme with
Km 0.8 uM. Xylulose 5-phosphate activates that dephosphorylation
with Ka 20 uM, was the only sugar phosphate to do so, and did not
activate the same enzyme on phosphorylase a or pyruvate kinase.

Enzyme and form. A PP2A A, C and B trimer acting on PKA-marked
PFKFB1 of l09_pfkfb1. Reactome lists PPP2R5D as the B subunit. The
purified B subunit was 52 kDa and resembled B alpha. The cell has no
cytosolic B56 delta trimer, so the soluble B55 trimer of l04_phax
stands for the responsive enzyme. Replace it if a distinct pool is
added.

l09_pfkfb1 removed the mark at a fixed 0.5/T. That fixed rate now
stands for phosphatase activity without the sugar phosphate, and
this module adds the part that follows xylulose 5-phosphate.

What distinguishes the changed form. Unmarked PFKFB1 has the lower
fructose 6-phosphate half point and half the bisphosphatase rate,
so fructose 2,6-bisphosphate rises and PFKL is activated. The signal
is a pentose phosphate intermediate made by the epimerase and
transketolase, so glucose carbon feeds forward to glycolysis.
PABIR1, ENSA and the adhesion anchor lower it by holding trimer.

With liver PFKFB1 and active PKA, compare marked PFKFB1 and
fructose 2,6-bisphosphate at 0, 0.02 and 0.2 U xylulose 5-phosphate.
One phosphate per subunit. Implemented from the equations. No run
has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_rpel1 import xylulose
from runs.contributions.l04_phax import pp2a
from runs.contributions.l09_pfkfb1 import basal, marked, phosphate_c


class PentoseSignalReset(Component):
    source = (
        "PMID 7592845, rat liver, measured Ka 20 uM and Km 0.8 uM, "
        "borrowed across species. Assume 1 mM per U for cytosolic "
        "sugar phosphates, as in l06_renbp, so the half point is "
        "0.02 U. Hepatocyte PFKFB1 is 3.85e4 copies per cell (PMID "
        "35579278), about 0.03 uM in an assumed 2 pL of cytosol and far "
        "below the Km, so the step is first order in marked enzyme. "
        "Assume 1/(U T) at saturating effector, the B55 hazard of "
        "l10_b55_akt. With the fixed 0.5/T of l09_pfkfb1 that is a "
        "threefold gain at 1 U trimer. The measured fold is not "
        "transferred. The effector is read and not consumed. The "
        "phosphatase is read and retained. Water buffered."
    )
    phosphatase: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(0.02 * U, within=(0.001, 1000))
    reset = cycle(rate=activity * phosphatase * marked * effector / (half + effector),
                  per_cycle=[move(1, marked, restored), form(1, phosphate)],
                  publish_extent=True)


# Marked PFKFB1 keeps its sharing policy in l09_pfkfb1.
parts: tuple[Component, ...] = (
    PentoseSignalReset(phosphatase=pp2a, effector=xylulose, marked=marked, restored=basal,
                       phosphate=phosphate_c).named("l10_pfkfb1_xu5p_pp2a_reset"),
)
start: dict[Stock, Quantity] = {}
