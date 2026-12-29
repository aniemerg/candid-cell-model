"""Which step makes KLF4 positive for MEIS2: a shared element, not a promoter.

O43474 (KLF4) with O14770 (MEIS2). PMID 21746878 (Bjerke, Hyman-Walsh
and Wotton 2011, Mol Cell Biol 31:3723-3733; COS, HeLa and HepG2 cells
with chromatin immunoprecipitation, promoter reporters and RNA
interference) reports that the PBX1 and MEIS2 homeodomain proteins
interact with KLF4 and can be recruited to DNA elements that carry a
KLF4 site or GC box alongside adjacent MEIS and PBX sites, that MEIS2
and PBX1 activate p15 and E-cadherin and that MEIS2 needs its
activation domain to do it, and that knocking down MEIS2 or PBX1 in
HepG2 cells lowered p15 expression and let more cells enter S phase.
Other genes with conserved sites for these factors are cooperatively
activated by KLF4 together with MEIS2 and PBX1.

Reading the sign from the record. The signed edge points from KLF4 to
MEIS2, but the record reports no effect of KLF4 on the MEIS2 gene or
on MEIS2 protein: there is no KLF4 occupancy of a MEIS2 promoter and
no change in MEIS2 level. What it reports is a protein contact and
cooperative output at a shared element. The positive effect is
therefore on what MEIS2 does, not on how much of it there is, and the
physiological step is recruitment of the MEIS2 partner to an element
that KLF4 is already on. Nothing here changes any MEIS2 pool's size.

Reusing the whole downstream. The target the record measured is
already built. l07_znf217_p15 owns the CDKN2B site, its message, its
translation into p15, the capture of CDC37-released CDK4 by p15, and
p15's own loss, citing PMID 9111314 for the CDK4 contact and PMID
18625718 for the ZNF217 and SMAD2 occupancies of the same site. This
module adds a third occupancy of that one site and gives it the same
template output as the SMAD2-induced state, so the message, the
protein and the CDK4 sequestration all follow without a second copy
of anything. MEIS2 and PBX1 come from the existing pair of
l04_hoxa3, which that module holds for HOXA3 assemblies and which
sequesters MEIS2 from CRBN turnover; KLF4 comes from the free pool of
l07_klf4, which it also spends at CDH1.

Two steps, not one concerted event. The record describes an element
with a KLF4 site or GC box and adjacent MEIS and PBX sites, so KLF4
binds the accessible site first, through the same ReporterBinding step
the SMAD2 induction uses, and the PBX1:MEIS2 pair then joins the
adjacent sites. The cooperativity is in the output: only the complete
element, carrying both, drives the template, and either partner
leaving stops it. That is the cleanest reading of a cooperative
activation whose order the record does not resolve, and it means the
two factors can be withdrawn independently, which is what the
knockdowns did.

What another component sees. More complete elements mean more CDKN2B
message, more p15 and more CDC37-released CDK4 held by it, so fewer
cyclin D1:CDK4 pairs assemble in l02_cdk4_release and l10_ccnd2 and
less reaches the CDK7 activation step and the UBTF and RB1 reactions
downstream of it. That is the S-phase entry the record measured,
expressed in this cell's own terms. Running the other way, each KLF4
on this element is one fewer at the CDH1 promoter of l07_klf4, and
each PBX1:MEIS2 pair here is one fewer for HOXA3 assembly in
l04_hoxa3, which also leaves that MEIS2 exposed to CRBN turnover
again. E-cadherin, the record's other target, is already KLF4's own
output in l07_klf4, and no second route to it is added.

Units and provenance. Measured: the KLF4 contact with PBX1 and MEIS2,
the composite element, the requirement for the MEIS2 activation
domain, the cooperative activation of p15, and the knockdown effect
on p15 and S phase (PMID 21746878). Borrowed: the whole accessible-site
binding and template output of l07_znf217_p15, reused unchanged so
all three occupancies of the CDKN2B site meet it on equal terms;
1/(U T) association and 0.5/T release, a 2 T dwell, for the cofactor
step, the scale that module's own InkCapture uses; two uses per T for
a shared pool from l09_turnover. Assumed: one KLF4 and one PBX1:MEIS2
pair per element, and KLF4 first. No affinity, occupancy, site count
or HepG2 measurement is converted to U or T, and the positive
regulation of the mitotic cell cycle in the annotation is represented
only through the p15 route the record itself measured.

Illustrative comparison, not a prediction. At the 0.001 U responsive
site supply l07_znf217_p15 uses, compare the CDKN2B message, p15,
p15:CDK4 and newly assembled cyclin D1:CDK4 with KLF4 alone, with the
PBX1:MEIS2 pair alone, and with both, which stands for the knockdowns;
then add ZNF217 to see the three occupancies divide one site pool.
Implemented and parse-checked only; not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_hoxa3 import pair as meis_pbx
from runs.contributions.l07_klf4 import factor as klf4
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_rbpms import ReporterBinding, ReporterOutput
from runs.contributions.l07_znf217_p15 import message, vacant
from runs.nuclear_inventory import cell, nucleus


class Klf4Element(ReporterBinding):
    source = (
        "PMID 21746878 places KLF4 on an element with a KLF4 site or "
        "GC box. Reuse the accessible-site binding of l07_znf217_p15 "
        "unchanged, so this occupancy and the ZNF217 and SMAD2 ones "
        "compete for the same footprint on the same terms. One KLF4 "
        "per element; no displacement of the other occupancies is "
        "inferred, only competition for a vacant site."
    )


class CofactorRecruitment(Component):
    source = (
        "PMID 21746878 reports PBX1 and MEIS2 recruited to adjacent "
        "MEIS and PBX sites of the same element through their contact "
        "with KLF4, with no affinity, stoichiometry or order measured. "
        "Assume one pair per element and KLF4 first, and borrow the "
        "1/(U T) association and 2 T dwell of the l07_znf217_p15 "
        "InkCapture. The pair is returned whole on release, and the "
        "MEIS2 in it stays sequestered from CRBN turnover as "
        "l04_hoxa3 describes while it is here."
    )
    site: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=association * site * pair,
                    per_cycle=[move(1, site, complete), spend(1, pair)], publish_extent=True)
    leave = cycle(rate=off * complete,
                  per_cycle=[move(1, complete, site), form(1, pair)])


partial, complete = states = tuple(cell.stock(nucleus, key, U) for key in (
    "cdkn2b_klf4", "cdkn2b_klf4_pbx1_meis2",
))
parts: tuple[Component, ...] = (
    # The KLF4-only element is claimed by its own release and by cofactor
    # recruitment, so it takes the one policy of this file. The CDKN2B site,
    # free KLF4 and the PBX1:MEIS2 pair keep the policies their owners hold
    # (l07_znf217_p15, l07_klf4 and l04_hoxa3) and get no second one here.
    # The complete element has one claim. No stock gains a supply or loss.
    RemodelerAccess(pool=partial).named("l12b_cdkn2b_klf4_access"),
    Klf4Element(free=klf4, vacant=vacant, bound=partial, opened=ac.opened,
                closed=ac.closed).named("l12b_cdkn2b_klf4_binding"),
    CofactorRecruitment(site=partial, pair=meis_pbx,
                        complete=complete).named("l12b_cdkn2b_cofactor_recruitment"),
    # Only the complete element drives the template, which is where the
    # cooperativity of the record lives. Same output step and same message
    # stock as the SMAD2-induced state of l07_znf217_p15.
    ReporterOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=complete, message=message).named("l12b_cdkn2b_cooperative_template"),
)
# Count one CDKN2B site across vacant, repressed, SMAD-induced and both
# states here; one KLF4 across its free pool, the CDH1 complex and both
# states here; and one PBX1:MEIS2 pair across its own pool, the HOXA3
# assembly and the complete element.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
