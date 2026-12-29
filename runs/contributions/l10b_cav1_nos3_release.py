"""R-HSA-202144. Caveolin-1 holds the coupled eNOS dimer through its
scaffolding domain, and calmodulin pulls it off only when HSP90 is
already on the enzyme.

Reactome takes eNOS:Caveolin-1:CaM:HSP90 at the plasma membrane to CAV1
plus eNOS:CaM:HSP90, citing Gratton et al. 2000 (J Biol Chem
275:22268-72, PMID 10781589). It lists the released CAV1 in the lipid
droplet compartment; this cell has no lipid-droplet caveolin, and the
binding and the competing use both sit at the surface, so the released
protein goes back to the plasma_membrane_cav1 pool of l07_foxo3_cav1.
That is a placement choice, not a measured destination.

What was missing. The cell already pairs the coupled NOS3 dimer with an
assembled cavin coat for NOSTRIN-driven internalization (l11_nostrin,
R-HSA-203565), which is a caveolar patch and a different event, and it
already scaffolds the dimer on an HSP90 dimer and recruits AKT1
(l10_enos_hsp90_akt, R-HSA-202137), whose author noted that scaffolded
dimers do not enter the CAV1 route. The direct inhibitory contact
between caveolin-1 and eNOS, and its release, had no representation.

What Gratton et al. measured, in bovine lung microvascular endothelial
cell lysates and with purified proteins. eNOS and HSP90 are both present
in the caveolin-1 immunoprecipitate. Purified eNOS binds GST-caveolin-1
specifically through the scaffolding domain, residues 82-101. Adding CaM
alone reduced eNOS binding only slightly and not significantly. With
HSP90 in the reaction, rising CaM significantly displaced both eNOS and
HSP90 from GST-caveolin. And eNOS prebound to HSP90 was less sensitive
to inhibition by the caveolin scaffolding peptide. So HSP90 both weakens
the hold and is what makes calcium-activated CaM able to break it.

The mechanism here keeps that contrast as the whole point. Free surface
caveolin holds either the bare coupled dimer (l07_klf2) or the
HSP90-scaffolded dimer (l10_enos_hsp90_akt). Both held forms leave their
own pool, so they stop making NO without any separate inhibition term:
the synthase components of l07_klf2 and l10_enos_hsp90_akt read those
pools directly. Release from the bare complex carries no calcium term at
all, matching the nonsignificant CaM effect without HSP90. Release from
the HSP90 complex adds a saturating calcium-stimulated term, and capture
onto it is weaker than onto the bare dimer.

Which pool is depleted, and where the released material acts again.
Holding depletes free plasma-membrane caveolin, which l07_foxo3_cav1
also spends to hold the EGF:EGFR dimer kinase-silent, so eNOS and EGFR
compete for the same caveolin through the one share that module owns:
sequestering caveolin on eNOS lifts the brake on EGFR. It also depletes
the coupled dimer that NOSTRIN internalization (l11_nostrin), NOSIP
docking (l11_nosip_nos3) and HSP90 scaffolding all draw on, and the
scaffolded dimer that AKT1 recruitment and Ser1177 phosphorylation
(l10_nos3_s1177) draw on. On a calcium rise the HSP90 complex gives back
both: the dimer returns to NO synthesis, which feeds the cytoglobin
cycle through l11_nos1 handles, and the caveolin returns to the free
surface pool where it can hold EGFR again or be retired by the
degradation l07_foxo3_cav1 owns.

Counts. One caveolin equivalent and one coupled dimer per complex, with
its two BH4 and, in the scaffolded form, its HSP90 dimer, all retained
through holding and release. No nucleotide is spent. Calmodulin itself
has no stock in this cell: every NOS component here reads free calcium
with a midpoint as the stand-in for calcium-activated CaM, and this
module does the same, so the calcium term absorbs CaM loading as well as
the displacement step.

Optional context. With a KLF2-driven NOS3 cohort and an HSP90 supply,
compare NO output, free caveolin and the held complexes at low calcium,
then raise calcium. Caveolin only slows NO while it is free to bind, and
only the HSP90 route reopens. Implemented from the equations and
parse-checked only. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l07_foxo3_cav1 import cav1
from runs.contributions.l07_klf2 import active as dimer
from runs.contributions.l10_enos_hsp90_akt import scaffolded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CaveolinHold(Component):
    source = (
        "R-HSA-202144, P29474 with Q03135. Measured, PMID 10781589: the "
        "contact is through the caveolin scaffolding domain, residues "
        "82-101; CaM alone does not significantly displace eNOS from "
        "caveolin; CaM displaces eNOS and HSP90 significantly when HSP90 "
        "is present; and eNOS prebound to HSP90 is less sensitive to the "
        "scaffolding peptide. No affinity, rate or CaM concentration is "
        "transferable from that work, so every number below is borrowed "
        "or assumed. Borrowed: the 1/(U T) unit encounter used for every "
        "other NOS3 partner contact in this cell, from the NOSTRIN "
        "caveolar pairing and the HSP90 scaffold; and the 1 U calcium "
        "midpoint of the NOS1 and NOS3 synthases in l11_nos1 and "
        "l07_klf2, which stands for calcium-activated calmodulin. "
        "Assumed: a 10 T basal residence rather than the 2 T escape used "
        "for the reversible NOS3 contacts, because caveolin is held to "
        "keep eNOS inactive and a 2 T escape would make it a weak "
        "inhibitor; a halved capture onto the HSP90-scaffolded dimer, "
        "carrying the direction of the reduced peptide sensitivity and "
        "not its magnitude; and a calcium-stimulated escape of 0.5/T at "
        "saturating calcium, set to the ordinary unit escape so that the "
        "stimulated route is fivefold the basal one. Set stimulated to "
        "zero for a complex without HSP90, which is how the measured "
        "difference between the two is encoded. The midpoint is positive, "
        "so the divisor is never zero. Not modeled: the AKT1 ternary "
        "complex, caveolin oligomer size, the stoichiometry of "
        "scaffolding-domain contacts per dimer, and phosphorylation of "
        "caveolin."
    )
    first: Stock = reads_amount(U)
    cav: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.1 / T, nonnegative=True)
    stimulated = parameter(0 / T, nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    join = cycle(rate=binding * first * cav,
                 per_cycle=[move(1, first, pair), spend(1, cav)], publish_extent=True)
    leave = cycle(rate=(basal + stimulated * ca / (midpoint + ca)) * pair,
                  per_cycle=[move(1, pair, first), form(1, cav)], publish_extent=True)


# Two held complexes are declared here and nowhere else. Every other
# stock is owned elsewhere: the free surface caveolin by l07_foxo3_cav1
# with its own translation, loss and share, the coupled dimer by
# l07_klf2 with the l11_nostrin share, the HSP90-scaffolded dimer by
# l10_enos_hsp90_akt with its own share, and free calcium by l01_cardiac.
# Each held pool is spent only by its own release, so neither needs a
# share policy of its own. The distinct names keep these
# scaffolding-domain complexes apart from the cav1_nos3 caveolar patch
# of l11_nostrin, which is a different event.
plain, with_hsp90 = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cav1_scaffolding_nos3_dimer", "cav1_scaffolding_nos3_dimer_hsp90",
))
parts: tuple[Component, ...] = (
    CaveolinHold(first=dimer, cav=cav1, pair=plain,
                 ca=calcium).named("l10b_cav1_nos3_scaffolding_hold"),
    CaveolinHold(first=scaffolded, cav=cav1, pair=with_hsp90, ca=calcium,
                 binding=0.5 / (U * T),
                 stimulated=0.5 / T).named("l10b_cav1_nos3_hsp90_scaffolding_hold"),
)
# Nothing is held before caveolin and the dimers are supplied.
start: dict[Stock, Quantity] = {state: 0 * U for state in states}
