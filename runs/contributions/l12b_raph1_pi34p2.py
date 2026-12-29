"""Where membrane lamellipodin sites come from: a PI(3,4)P2-gated step
that converts a finite cytosolic RAPH1 cohort into the sites l01_enah
spends on Mena.

Implemented and parse-checked only. Not exercised in a run: no step,
import or simulation of this module has been performed, so nothing here
is demonstrated behaviour.

Evidence
--------
Q70E73 (UniProtKB 2026_04, RAPH1, lamellipodin): mediator of localized
membrane signals, GO:0030674 enables protein-macromolecule adaptor
activity (IBA) and GO:0048858 involved_in cell projection morphogenesis
(IBA). Both are inferred-by-ancestor codes with no experiment behind
them, so the entry's own reference PMID 15469845 is used instead.

PMID 15469845 (Krause et al. 2004, Dev Cell 7:571-583; mouse and human
cultured cells, binding assays, imaging and RNAi). Measured and used
here: lamellipodin contains a PH domain that binds specifically to
PI(3,4)P2, that PH domain localizes to ruffles in PDGF-treated
fibroblasts, lamellipodin and Ena/VASP colocalize at the tips of
lamellipodia and filopodia, overexpression raises lamellipodial
protrusion velocity and knockdown lowers it and decreases F-actin
content. The paper reports a lipid specificity, not an affinity or a
rate.

What is coded
-------------
The RAPH1-Ena/VASP arm is already in this cell: l01_enah spends a
membrane_raph1_sites unit per recruited Mena, and l02_riam_enah competes
with it for the same Mena pool. What that arm never had is a source for
those sites - the stock is a bare input with no process behind it. The
limiting subunit asked after is exactly that site, and this module makes
it, from a finite cytosolic RAPH1 cohort, gated on PI(3,4)P2.

So the chain now runs lipid to site to recruited Mena to barbed-end
elongation: raising PI(3,4)P2 raises membrane sites, which draw Mena out
of the pool l12_tes owns, which leaves less Mena for RIAM in
l02_riam_enah and for testin and vinculin capture, and ends in ACTB
monomers moving into filament through the l12_fmnl2_end route that
l01_enah already uses. Lowering the lipid closes the step and the arm
goes quiet, which is the conditional the record supports: the signal is
asymmetrically localized and the PH domain follows it.

Approximations, stated
----------------------
Assumed: the PH-domain contact is a gate on the recruitment rate rather
than an occupancy that consumes a lipid. One lipid per site would have
to be returned when the site is spent, and the site leaves this module's
accounting when l01_enah hands it to Mena, so occupancy could not be
balanced without rewriting that arm. A half point of 1 U for the gate is
a placeholder, with no mapping from amounts to a membrane lipid density.

Assumed: the 1/T recruitment hazard, matching the handoff scales used
around it, and absorbing diffusion to the membrane, the myristoyl-free
soluble state and any clustering before Mena arrives. No release step
back to the cytosol is added: the existing arm retains lamellipodin in
its recruited states and never returns it, so adding a release here
would give the site a second drawer and need a policy in its owner file
for a step the records do not describe. Making the arm reversible is the
replacement, and belongs with that owner.

Not coded: this cell has no route to PI(3,4)P2 - no PI 3-kinase product
and no 5-phosphatase act on the PI(4,5)P2 of l05_bdkrb2 here - so the
pool is declared as a supplied input with this module as its owner, for
whoever adds that route. Unknown, not zero: there is no lipid and no
cytosolic RAPH1 by default, and no turnover owner for the protein; the
records give neither an abundance nor a half-life for it.

The paper also reports recruitment of lamellipodin by two pathogens.
That is out of scope for this cell and is not modelled.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_enah import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LipidGatedRecruitment(Component):
    source = (
        "PMID 15469845: the lamellipodin PH domain binds specifically to "
        "PI(3,4)P2 and localizes to ruffles, and lamellipodin sits with "
        "Ena/VASP at lamellipodial and filopodial tips. Measured in "
        "specificity and direction only. Assumed: a 1/T recruitment "
        "hazard, a 1 U gate half point and one membrane site per "
        "recruited molecule. The hazard absorbs diffusion to the "
        "membrane and any clustering before Mena is captured."
    )
    soluble: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    recruitment = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    recruit = cycle(
        rate=recruitment * soluble * lipid / (half + lipid),
        per_cycle=[spend(1, soluble), form(1, sites)],
        publish_extent=True,
    )


soluble = cell.stock(cytosol, "cytosolic_raph1", U)
lipid = cell.stock(cytosol, "membrane_pi_3_4_p2", U)
# membrane_raph1_sites keeps its declaration and starting amount in
# l01_enah; this module only forms into it, which needs no policy, and
# the Mena recruitment there remains its only drawer. The cytosolic
# cohort has one drawer, this step, and the lipid is read, not spent.
parts: tuple[Component, ...] = (
    LipidGatedRecruitment(soluble=soluble, lipid=lipid,
                          sites=site).named("l12b_raph1_pi34p2_recruitment"),
)
# At a fixed cytosolic cohort, vary the lipid and compare membrane sites,
# the Mena taken from the shared pool against RIAM and testin, and the
# ACTB moved into filament. Every molecule leaving the cytosolic pool
# appears as one site.
start: dict[Stock, Quantity] = {soluble: 0 * U, lipid: 0 * U}
