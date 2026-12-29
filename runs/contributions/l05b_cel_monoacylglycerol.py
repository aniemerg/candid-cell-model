"""R-HSA-192425. CEL finishes the monoacylglycerol, and what it
finishes is the cell's own GPR119 agonist.

Event: Reactome human release 99, R-HSA-192425, monoacylglycerol
digestion by CEL (P19835) in digestion of dietary lipid, reference
PMID 2318975 (Bernback, Blackberg and Hernell 1990, J Clin Invest
85:1221-6, PMC296555, in vitro digestion of human milk triacylglycerol
by purified human gastric lipase, colipase-dependent pancreatic lipase
and bile salt-stimulated lipase, the same gene product as pancreatic
CEL).

What the source settles. Measured there: colipase-dependent lipase
alone leaves monoacylglycerol as the main product, and adding bile
salt-stimulated lipase hydrolyzes the monoacylglycerol too, completing
digestion to glycerol and free fatty acids; bile salt had to be present
for the enzyme to act. So this step is limited by two incoming things,
and both are in the model: the monoacylglycerol an upstream lipase
leaves behind, and luminal bile salt. Inferred, not directly assayed
here: because complete digestion to glycerol was reached, the enzyme
must cut the sn-2 ester, so it is applied to a 2-monoacylglycerol.
The relative rate of this branch against the enzyme's di- and
triacylglycerol activity is not resolved in that work.

What changes over time, and what another component sees. The substrate
is the outside 2-oleoylglycerol pool l06_gpr119 owns, the endogenous
GPR119 agonist in its intestinal mode. Hydrolysis therefore does two
things at once: it ends lipid sensing, because the agonist it consumes
is no longer available to occupy GPR119, lowering Gs exchange, cAMP and
the amplified GIP release in l05_progip; and it hands on two products
that are each already used. Glycerol joins the external pool AQP3
(l08_aqp3) and AQP9 (l08_aqp9) carry inward to the cytosolic glycerol
that glycerol kinase phosphorylates (l03_gk, measured Km there), and
oleate joins the outside pool FATP4 takes up for ER-face trapping
(l08_fatp4). The whole step is conditional on bile salt: with the
canalicular supply off there is no activation and the agonist survives.

Boundaries. This is not the l10_mgll reaction: that one is a cytosolic
MGLL dimer acting on the 2-MAG l06_dagla makes from a PLC pulse,
releasing arachidonate into the cytosol. This one is extracellular CEL
on a luminal 2-MAG, releasing oleate and glycerol outside. The two
routes meet only downstream, at the cytosolic glycerol pool, once a
glycerol pore has carried this glycerol in. As in l11_cel and
l01_npc1l1, cytosol indexes the absorptive cell's outside faces, and
neither the enzyme nor the intact ester crosses the membrane.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05b_cel_sterol_ester import luminal_bile
from runs.contributions.l06_gpr119 import lipid as luminal_2og
from runs.contributions.l08_aqp3 import outside as external_glycerol
from runs.contributions.l08_fatp4 import outside as outside_oleate
from runs.contributions.l11_cel import enzyme


class MonoacylglycerolDigestion(Component):
    source = (
        "R-HSA-192425, PMID 2318975. Borrowed from l11_cel, which owns "
        "the external active CEL pool: 1/(U T) activity, a 1 T mean wait "
        "at unit active enzyme, and an already accessible substrate "
        "cohort. Borrowed from l05b_cel_sterol_ester: the same bile salt "
        "gate and 1 U midpoint, so one luminal bile salt pool sets both "
        "CEL activities on one scale. Measured: the bile salt "
        "requirement and the fact that this enzyme, unlike the "
        "colipase-dependent lipase, clears monoacylglycerol. Assumed: no "
        "bile-salt-free floor for this branch, carried over from the "
        "cholesteryl ester branch, since PMID 2318975 ran with bile salt "
        "throughout and gives no activity without it; this is the "
        "weaker-supported half of the gate and is replaceable. The "
        "denominator cannot vanish: half is 1 U. Water and protons "
        "buffered; the bile salt is an activator and is not consumed. "
        "What the effective form absorbs: as in l11_cel the enzyme is "
        "read and never occupied, so CEL's several substrates do not "
        "compete for it here and no enzyme-substrate complex is counted. "
        "One ester bond per turnover gives one glycerol and one oleate."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    glycerol: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=activity * enzyme * substrate * activator / (half + activator),
        per_cycle=[spend(1, substrate), form(1, glycerol), form(1, acid)],
        publish_extent=True,
    )


# No new stock is needed: substrate, activator and both products already
# have owners (l06_gpr119, l05b_cel_sterol_ester, l08_aqp3, l08_fatp4),
# and the enzyme keeps its one supply and one loss in l11_cel. GPR119
# binding and this reaction now both draw on the outside 2-oleoylglycerol
# pool, so its owner carries one allocation policy for it.
parts: tuple[Component, ...] = (
    MonoacylglycerolDigestion(
        enzyme=enzyme, substrate=luminal_2og, activator=luminal_bile,
        glycerol=external_glycerol, acid=outside_oleate,
    ).named("l05b_cel_monoacylglycerol_hydrolysis"),
)
# To exercise the step, add outside 2-oleoylglycerol with external active
# CEL and canalicular taurocholate, and compare with the bile salt supply
# off: the same agonist then stays on GPR119 instead of becoming glycerol
# and oleate.
start: dict[Stock, Quantity] = {}
