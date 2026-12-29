"""R-HSA-200718 and R-HSA-200711. MTHFD1 oxidizes the serine carbon on
hexaglutamate folate, its cyclohydrolase domain hands the product to
GART, and its synthetase domain loads free formate onto the same long
tail under potassium.

Reactome runs this on polyglutamylated folate: 5,10-methenyl-THFPG and
5,10-methylene-THFPG with NADP+ and NADPH, catalysed by a cytosolic
MTHFD1 dimer. The monoglutamate dehydrogenase is already in this cell,
in both directions, in l10_mthfd1, and the monoglutamate cyclohydrolase
is the hydrolyze and reverse pair inside l06_mthfs. The polyglutamate
species are also already here: l10_dhf_tail builds THF-Glu6 through FPGS
and lets SHMT1 load a serine carbon onto it as methylene-THF-Glu6, and
GART donates from 10-formyl-THF-Glu6. The gap was between them. Nothing
consumed methylene-THF-Glu6 except the reverse SHMT1 step, and
10-formyl-THF-Glu6 could only be reached by elongating the monoglutamate
formyl folate. The oxidative route from the serine carbon on a long tail
to purine synthesis on the same long tail was missing, so this adds the
dehydrogenase Reactome names and the cyclohydrolase step that makes its
product usable.

On the dimer in the event label. Villar et al. 1985 (J Biol Chem
260:2245-52, PMID 3871768) purified C1-tetrahydrofolate synthase from
rabbit liver and separated its domains. The tryptic fragment carrying
the methylene-THF dehydrogenase and methenyl-THF cyclohydrolase
activities is a monomer of 36,000 in most buffers, a dimer only in
phosphate; the chymotryptic fragment carrying the 10-formyl-THF
synthetase activity is a dimer of 66,000 subunits; and the Km values of
substrates for both fragments equal those of the native enzyme.
Differential scanning calorimetry put the two activities on two domains.
Hum et al. 1988 (J Biol Chem 263:15946-50, PMID 3053686) cloned the
human trifunctional enzyme and gave it one primary structure. So the
dimer in the Reactome label is the native trifunctional protein, and
dimerization is not what limits the dehydrogenase: both reactions here
are modeled on the same site pool at the same per-site scale, which is
what the matched Km values support, and no separate dimer state is
invented. Villar et al. also report that the synthetase activity needs
ammonium or potassium for full activity while the dehydrogenase and
cyclohydrolase do not. That ion dependence does apply to R-HSA-200711
below, the third activity of the same protein.

R-HSA-200711, the synthetase on the same tail. Reactome ligates free
formate to THFPG with ATP to give 10-formyl-THFPG. The monoglutamate
version is the load step of l10_formate, which spends one ATP per
captured carbon and has no ion term. On the hexaglutamate tail the step
was absent: THF-Glu6 could only take a carbon from serine through SHMT1,
so free formate, which l10_formate traps on monoglutamate THF and
ALDH1L1 burns to CO2, had no route onto a long tail at all. Here it
gets one, and that route carries the measured potassium requirement:
Villar et al. found the 10-formyl-THF synthetase activity of the native
enzyme needs ammonium or potassium ions for full catalytic activity,
with the same ion effect on the isolated large fragment and no such
requirement reported for the other two activities. The cytosolic
potassium that the Na/K-ATPase of l10_nak maintains is read here as that
activating ion, never spent, so the branch is conditional on the pump
keeping the cytosol loaded.

Which free partner becomes limiting, and what sees it. The shared
active_mthfd1 site pool of l06_mthfs, which that module supplies and
retires, and which the monoglutamate dehydrogenase (l10_mthfd1), the
monoglutamate cyclohydrolase (l06_mthfs) and the ATP-driven formate
synthetase (l10_formate) all read. The hexaglutamate branch is a fourth
draw on the same protein, so loading long tails with FPGS slows the
monoglutamate routes at fixed enzyme. The second limiting partner is
NADP+ and NADPH, shared with TXNRD1, the DHFR return routes and the
hexaglutamate DHFR reductions in l10_dhf_tail, so the direction this
branch runs depends on the same redox pair those spend. For the
synthetase the contested partners are cytosolic formate, which
l10_formate's monoglutamate ligation and ALDH1L1 oxidation to CO2 draw
on through the access policy that module owns; cytosolic ATP, which the
whole cell spends; and THF-Glu6 itself, which SHMT1 long-tail loading
and FPGS elongation already spend and which gets its missing split in
l10_dhf_tail with this change.

What the products are used for. Methenyl-THF-Glu6 is passed on by the
cyclohydrolase to the 10-formyl-THF-Glu6 pool that GART already draws
on for formyl-GAR, with its hexaglutamate access policy already in
place, and that FPGS can extend to Glu7. Running the dehydrogenase the
other way returns the carbon to methylene-THF-Glu6, where SHMT1 can give
it back to glycine. So a serine carbon loaded on a hexaglutamate tail now
has a route to purine synthesis without ever returning to the
monoglutamate pool.

Counts. One folate backbone with its six glutamates per molecule,
conserved across THF, methylene, methenyl and 10-formyl forms. One
NADP(H) per dehydrogenase turnover, one ATP to ADP and phosphate per
formate loaded, and one carbon per loaded folate. Water and protons
buffered, as in the monoglutamate steps.

Optional context. With an FPGS pulse and serine, compare formyl-GAR
made from the hexaglutamate route against the monoglutamate route at
fixed MTHFD1, and follow methylene, methenyl and formyl hexaglutamate
with NADPH left for TXNRD1. Then add free formate and compare the two
entry points for the same tail, and lower cytosolic potassium to see the
synthetase branch fall while the other two hold. Implemented from the
equations and parse-checked only. No run has exercised this module.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l05_lss import formate
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l06_mthfs import mthfd1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dhf_tail import formyl, methylene6, thf6
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_mthfd1 import FolateRedox
from runs.contributions.l10_nak import phosphate_c, potassium_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LongTailFolateRedox(FolateRedox):
    source = (
        "R-HSA-200718, P11586. Reuse the l10_mthfd1 reaction unchanged on "
        "the hexaglutamate pair. Measured, PMID 3871768: the Km values of "
        "substrates for the isolated dehydrogenase and cyclohydrolase "
        "domain equal those of the native enzyme, which is the ground for "
        "keeping one per-site scale rather than inventing a dimer-only "
        "rate. Assumed, following the convention l10_dhf_tail set for "
        "every long-tail step: no chain-length discrimination at low "
        "occupancy, because the chain-dependent folate binding of PMID "
        "2445177 does not establish a human Glu6 turnover. Inherited from "
        "l10_mthfd1: the symmetric 1/(U U T) turnover and unit apparent "
        "equilibrium quotient pending local free-cofactor data, which is "
        "what lets the branch run either way on the shared NADP(H) pair."
    )


class LongTailCyclohydrolase(Component):
    source = (
        "P11586 cyclohydrolase domain, the same step l06_mthfs runs on "
        "monoglutamate methenyl and 10-formyl folate, here on the "
        "hexaglutamate pair. Borrowed: that module's 1/(U T) exchange per "
        "unit enzyme in both directions, with equal effective forward and "
        "reverse constants, buffered water and protons and no channeling. "
        "Measured, PMID 3871768: the dehydrogenase and cyclohydrolase "
        "activities share one domain and one active site, so the same site "
        "pool serves both components here. What the equal constants "
        "absorb: the ring-opening equilibrium at cytosolic pH, which is "
        "not resolved for either chain length in this cell."
    )
    hydrolase: Stock = reads_amount(U)
    methenyl: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = flow(source=methenyl, target=donor,
                     rate=exchange * hydrolase * methenyl, publish_total=True)
    reverse = flow(source=donor, target=methenyl,
                   rate=exchange * hydrolase * donor, publish_total=True)


class LongTailFormateLigation(Component):
    source = (
        "R-HSA-200711, P11586 synthetase domain, EC 6.3.4.3, the step "
        "l10_formate runs on monoglutamate THF, here on THF-Glu6. "
        "Borrowed from that module: the 1/(U U U T) dilute capture with "
        "one ATP hydrolysed per carbon trapped and the folate retained "
        "until a consumer releases it. Measured, PMID 3871768: the "
        "synthetase activity requires ammonium or potassium ions for full "
        "catalytic activity, and the isolated large fragment carrying "
        "that activity responds to the ions in the same way, while the "
        "dehydrogenase and cyclohydrolase do not. That work is on rabbit "
        "liver C1-tetrahydrofolate synthase, so the requirement is "
        "borrowed as a direction for the human enzyme PMID 3053686 "
        "cloned; the paper gives no activation constant. Assumed: a "
        "hyperbolic ion term with a 0.5 U midpoint against the 2 U "
        "resting cytosolic potassium of l10_nak, which leaves the branch "
        "at about four-fifths of full activity at rest and sensitive in "
        "both directions. The midpoint is positive, so the divisor is "
        "never zero even if the pump is switched off. Assumed, following "
        "l10_dhf_tail: no chain-length discrimination at low occupancy. "
        "Not modeled: ammonium as the alternative ion, which has no stock "
        "here, and the reverse hydrolysis of 10-formyl folate."
    )
    ligase: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ion: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    midpoint = parameter(0.5 * U, within=(0.001, 1000))
    load = cycle(
        rate=capture * ligase * carbon * free * atp * ion / (midpoint + ion),
        per_cycle=[spend(1, carbon), move(1, free, loaded), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


# One new stock, declared and started here only. The enzyme is the
# active_mthfd1 pool of l06_mthfs, read as catalyst and retained; the
# methylene hexaglutamate and the 10-formyl hexaglutamate belong to
# l10_dhf_tail, which carries the access policy on the formyl pool and
# now on the methylene pool as well; NADP and NADPH belong to l05_txnrd1.
# The methenyl pool is spent by both components below, so this file, as
# its owner, carries its one share policy.
methenyl6 = cell.stock(cytosol, "methenyl_thf_glu6", U)
# formyl[4] is ten_formyl_thf_glu6, the sixth entry of the Glu2 to Glu7
# series l10_dhf_tail declares.
parts: tuple[Component, ...] = (
    LongTailFolateRedox(sites=mthfd1, ene=methylene6, enyl=methenyl6, oxidized=nadp,
                        reduced=nadph).named("l10b_mthfd1_glu6_dehydrogenase"),
    LongTailCyclohydrolase(hydrolase=mthfd1, methenyl=methenyl6,
                           donor=formyl[4]).named("l10b_mthfd1_glu6_cyclohydrolase"),
    LongTailFormateLigation(ligase=mthfd1, carbon=formate, free=thf6, loaded=formyl[4],
                            ion=potassium_in, atp=atp_c, adp=adp_c,
                            pi=phosphate_c).named("l10b_mthfd1_glu6_formate_ligation"),
    Access(pool=methenyl6).named("l10b_methenyl_hexaglutamate_access"),
)
start: dict[Stock, Quantity] = {methenyl6: 0 * U}
