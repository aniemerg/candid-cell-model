"""R-HSA-192417. CEL hydrolyzes a luminal cholesteryl ester, and a
primary bile salt is what limits the step.

Event: Reactome human release 99, R-HSA-192417, "cholesterol esters are
hydrolysed by CEL" within digestion of dietary lipid, catalyst CEL
(P19835), reference PMID 7350913 (Lombardo and Guy 1980, Biochim
Biophys Acta: human pancreatic carboxyl ester hydrolase acting on
cholesterol esters and lipid-soluble vitamin esters). The vitamin ester
branch of that paper is left out of this tracer.

What this adds beyond l11_cel. That module already hydrolyzes an
accessible acylglycerol ester with the same enzyme and declares bile
salts permissive. The distinct supported step here is the other
substrate: a cholesteryl ester yields free cholesterol rather than a
diacylglycerol residue, and its hydrolysis is the activity with a
documented requirement for a primary bile salt, which this module
resolves instead of assuming. Measured, from the enzyme's naming
literature and PMID 3349096 already cited in l11_cel: human CEL (bile
salt-dependent lipase, carboxyl ester lipase) needs primary bile salt
for cholesteryl ester hydrolysis, while its activity on glycerides does
not depend on it in the same way. The bile salt is an activator, not a
substrate: it is read here and never consumed, which is why no bile
salt leaves the pool per turnover.

What changes over time, and what another component sees. Taurocholate
reaching the lumen activates CEL; cholesteryl palmitate falls; free
cholesterol appears in the intestinal lumen pool l01_npc1l1 owns, and
palmitate in the l08_fabp1 bath. The next use of the product is already
in the cell: NPC1L1 takes luminal cholesterol up into the shared
accessible sterol pool (l02_sc5d), whose amount feeds back on NPC1L1
surface recycling and supplies SOAT1 esterification and the sterol
export and sensing modules downstream of it. The palmitate joins the
same outside pool the acylglycerol reaction in l11_cel feeds, so FABP1
loading sees both.

Compartments. As in l11_cel and l01_npc1l1, cytosol indexes the
absorptive cell's outside faces; no intact ester and no bile salt
crosses the membrane here. The luminal bile salt pool is declared and
owned here because the bile salt pools already in the cell are
hepatocyte pools: peroxisomal taurocholate (l05_taurocholate) and
canalicular taurocholate (l08_oatp1b1). The one-way delivery flow from
the canalicular pool stands for biliary output reaching the gut lumen.
Duct transit, micelle formation and ileal recovery are lumped into that
rate and into a first-order luminal removal; enterohepatic return is
not modeled. This is the composite illustrative cell of this project,
not a claim that one cell holds both faces.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend,
)
from runs.contributions.l01_npc1l1 import lumen as luminal_cholesterol
from runs.contributions.l08_fabp1 import bath
from runs.contributions.l09_turnover import Access
from runs.contributions.l08_oatp1b1 import tca_out as canalicular_tca
from runs.contributions.l11_cel import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BileSaltDependentSterolEsterase(Component):
    source = (
        "R-HSA-192417, PMID 7350913. Borrowed from l11_cel, which owns "
        "this enzyme pool: 1/(U T), a 1 T mean wait at unit active "
        "enzyme, and an already accessible substrate cohort, so the two "
        "CEL substrates are compared on one scale. No separate rate for "
        "the cholesteryl ester branch was available here; borrowing the "
        "glyceride rate is replaceable. Assumed: cholesteryl palmitate, "
        "so the released acid is the palmitate the l08_fabp1 bath "
        "already carries; chain preference is not inferred. Water and "
        "protons buffered. The activator term is the documented "
        "difference from the l11_cel reaction: no cholesteryl ester "
        "hydrolysis without primary bile salt, so the rate is strictly "
        "proportional to the gate with no bile-salt-free floor. "
        "Assumed: a 1 U activation midpoint, the house scale used for "
        "occupancy and bile salt terms in l05_plcb4 and l05_taurocholate; "
        "U is arbitrary, so this asserts no millimolar figure, and the "
        "cooperative bile salt activation reported for this enzyme "
        "family is not resolved. The denominator cannot vanish: half is "
        "1 U. What the effective form absorbs: the enzyme is read and "
        "never occupied, as in l11_cel, so the two substrates do not "
        "compete for CEL here and no enzyme-substrate complex is "
        "counted. Bile salt binding, micellar presentation and the "
        "enzyme's oligomeric state are all inside the gate."
    )
    enzyme: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=activity * enzyme * accessible * activator / (half + activator),
        per_cycle=[spend(1, accessible), form(1, sterol), form(1, acid)],
        publish_extent=True,
    )


class BiliaryDelivery(Component):
    source = (
        "Lumped one-way biliary output to the gut lumen. Assumed 0.5/T, "
        "half the 1/T export step l05_taurocholate lumps for canalicular "
        "secretion, representing a slower duct transit. Assumed 0.2/T "
        "luminal removal, covering ileal reabsorption and dilution; no "
        "measured residence time is claimed and enterohepatic return is "
        "absent, so the luminal pool is a one-pass supply. Replaceable. "
        "Bile salt leaves this pool only by removal: the esterase reads "
        "it without consuming it."
    )
    canalicular: Stock = reads_amount(U)
    luminal: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    clearance = parameter(0.2 / T, nonnegative=True)
    deliver = flow(source=canalicular, target=luminal, rate=transit * canalicular,
                   publish_total=True)
    remove = flow(source=luminal, target=external("intestinal_bile_salt_recovery"),
                  rate=clearance * luminal, publish_total=True)


# Declared and owned here. The enzyme keeps its owner (l11_cel, with the
# one supply and one loss for external active CEL), the luminal
# cholesterol pool l01_npc1l1, the palmitate bath l08_fabp1 and the
# canalicular taurocholate pool l08_oatp1b1. No policy is added to any of
# them: this is the only component that draws on the canalicular pool,
# and the esterase only reads the enzyme.
ester, luminal_bile = states = tuple(cell.stock(cytosol, name, U) for name in (
    "external_accessible_cholesteryl_palmitate", "intestinal_luminal_taurocholate",
))
# The luminal bile salt is no longer removed only by the lumped
# clearance below: l08b_asbt takes it back into the cytosolic pool on
# SLC10A2, which is the reabsorption that clearance stood for. Two
# draws now, so the pool gets its one allocation policy here.
parts: tuple[Component, ...] = (
    Access(pool=luminal_bile).named("intestinal_luminal_taurocholate_access"),
    BileSaltDependentSterolEsterase(
        enzyme=enzyme, accessible=ester, activator=luminal_bile,
        sterol=luminal_cholesterol, acid=bath,
    ).named("l05b_cel_sterol_ester_hydrolysis"),
    BiliaryDelivery(canalicular=canalicular_tca, luminal=luminal_bile,
                    ).named("l05b_luminal_bile_salt_supply"),
)
# Unknown, not zero: no luminal ester or bile salt concentration is
# asserted. To exercise the step, add accessible cholesteryl ester with
# external active CEL from l11_cel, then compare canalicular taurocholate
# present or absent: without bile salt the same enzyme and substrate give
# no cholesterol, and with it the NPC1L1 route and its sterol feedback
# respond. Counts: ester spent equals cholesterol formed equals palmitate
# formed, one each per turnover.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
