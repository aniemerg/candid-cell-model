"""Take the nuclear SMAD3:SMAD4 trimer out of circulation on SKIL (SnoN),
draw NCOR1 onto it, and give the bound SKIL back to the proteasome.

Reactome R-HSA-173481 "SKI/SKIL binds SMAD complex, suppressing TGF-beta
signaling" (human release 99, in R-HSA-2173795). The annotated reaction
takes nuclear p-2S-SMAD2,3:SMAD4, SKI/SKIL and NCOR1/NCOR2 to one
p-2S-SMAD2,3:SMAD4:SKI/SKIL:NCOR complex.

Measured context, all qualitative. PMID 10531062 (Stroschein et al.,
Science 1999) and PMID 10485843 (Luo et al., Genes Dev 1999) show SnoN
(SKIL, P12757) and SKI binding SMAD2, SMAD3 and SMAD4 in mammalian cells
and recruiting N-CoR to repress TGF-beta target transcription; PMID
10549282 (Sun et al., Mol Cell 1999) maps the SKI contact to SMAD3 and
the repression to N-CoR. PMID 10535941 (Sun et al., PNAS 1999) shows
both proteins are lost within about 30 min of TGF-beta in a
proteasome-dependent way, and PMID 11389444 (Bonni et al., Nat Cell Biol
2001) identifies a TGF-beta-induced SMAD2-SMURF2 ubiquitin ligase
complex that targets SnoN. None of these papers reports an affinity, a
rate or a stoichiometry, so every number below is borrowed or assumed.

Which arm, and why not SKI. The SKI arm against a SMAD trimer already
exists in this cell: l09_ark2c binds free SKI to the SMAD1:SMAD4
heterotrimer and commits trimer-associated SKI to the nuclear
proteasome, and l07_ski_smad7 pairs SKI with SMAD4 at the SMAD7 SBE.
Repeating that geometry on the TGF-beta trimer would be a parallel
implementation, so this module takes the SKIL arm, which nothing here
covers, and adds the NCOR recruitment that distinguishes the annotated
complex from plain SKI binding. The SMAD2:SMAD4 member of the input set
is left to l07_rbpms; the substrate here is the SMAD3:SMAD4 trimer of
l07_smad7_pai, which is the form the SKI/SnoN papers assay on SMAD3.

What is reused. Free SnoN already exists as l12_skil.snon (free_skil),
which holds SnoN on the SMAD2 reporter pair of l07_rbpms, and that
module already tags it, delivers tagged_skil to the nuclear proteasome
and counts peptide equivalents. This module declares no SKIL pool, no
supply and no loss of its own: it draws on that free pool and hands
committed SnoN back to the same tagged_skil stock, so the two SMAD
complexes compete for one SnoN pool and share one disposal route.

What is accounted for. One SKIL per trimer, one NCOR1 per bound trimer,
and one ubiquitin package per committed SKIL. The trimer is returned
intact when SKIL detaches or is committed, keeping its one SMAD4 and
four phosphates, and NCOR1 is returned intact when it unloads. Only
SKIL leaves as material: committed SKIL carries one nuclear ubiquitin
donor equivalent from l09_spop into the shared nuclear proteasome, so
nuclear proteasome capacity is the shared quantity this spends. NCOR1 is
sequestered, never consumed.

What the effective term absorbs. `commit` is an effective second-order
rate standing in for the ligase step itself: the nuclear SMAD2-SMURF2
complex of PMID 11389444 and the RNF111 route of PMID 17510063, neither
of which is read here, so no ligase abundance limits it yet. Free SnoN
is a scenario input that starts empty with its owner, as free SKI and
free NCOR1 do, so this route is silent until a run supplies it; delayed
TGF-beta-induced SKIL transcription, the second half of the negative
feedback in PMID 10531062, is excluded over an early pulse as in
l12_skil. Because the commit step runs off the SMAD-bound complex only,
free SnoN is not drawn down faster until a trimer appears, which is the
direction the SMAD2/3-to-SKI/SKIL ratio dependence in the Reactome
summary describes.

Which free partner becomes limiting, and who sees it. Free SnoN is now
shared: l12_skil silences the SMAD2 reporter pair with it, so SnoN held
on the SMAD3:SMAD4 trimer here is SnoN that cannot silence the reporter,
and committed SnoN leaves through the same tagged pool. Free NCOR1
(l10_ppara.available_ncor1) is the other shared one: l07_setd5, l04_rbpj_ncor,
l04_nicd1_import, l07_nr1d1, l07_thap7, l07_runx1t1, l04_abca1_ppara and
the PPARA mask in l10_ppara all draw on the same pool, so every one of
those repression steps sees less NCOR1 while this complex holds it. That
pool is a scenario input that starts at zero in its owner, so the NCOR1
load is conditional on a run that supplies it, while the SKIL arm runs
without it. On the SMAD side the trimer is the limiting partner: trimer
held here is lost to the SERPINE1 footprint and the SMAD7 SBE induction
in l07_smad7_pai and l07_ski_smad7, to the CDK8/9 linker mark in
l09_smad_linker, to PARP1 in l07_parp1_smad, and to the PPM1A reset in
l07_smad3_reset, so SERPINE1 and SMAD7 message both fall.

Compare an equal TGFBR1 pulse with free SnoN present and absent, and at
zero against positive NCOR1, following serpine1_smad3_smad4, smad7_mrna,
smad_reporter_skil, free nuclear proteasome capacity and
skil_peptide_equivalents. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_spop as n, l09_turnover as p
from runs.contributions.l07_smad7_pai import trimer
from runs.contributions.l10_ppara import ncor
from runs.contributions.l12_skil import snon, tagged
from runs.nuclear_inventory import cell, nucleus


class SkilRepression(Component):
    source = (
        "PMIDs 10531062, 10485843, 10549282, 10535941 and 11389444 give "
        "the contacts, the corepressor and the proteasome dependence but "
        "no constants. Borrow the 1/(U T) encounter and 2 T residence "
        "that l09_ark2c uses for SKI on the SMAD1 trimer, and assume "
        "NCOR1 loads and leaves on the same scales. Commit the bound "
        "SKIL at the l09_spop unit nuclear tagging scale, an effective "
        "rate for an unmodelled nuclear E3. Dilute, unsaturated regime."
    )
    skil: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ncor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    commit = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * trimer * skil,
                 per_cycle=[spend(1, trimer), spend(1, skil), form(1, held)], publish_extent=True)
    detach = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, trimer), form(1, skil)])
    load = cycle(rate=binding * held * ncor,
                 per_cycle=[spend(1, held), spend(1, ncor), form(1, loaded)], publish_extent=True)
    unload = cycle(rate=release * loaded,
                   per_cycle=[spend(1, loaded), form(1, held), form(1, ncor)])
    tag = cycle(rate=commit * held * donor,
                per_cycle=[spend(1, held), spend(1, donor), form(1, trimer), form(1, tagged)],
                publish_extent=True)


held, loaded = (cell.stock(nucleus, key, U) for key in (
    "smad3_smad4_skil", "smad3_smad4_skil_ncor1",
))
# Free SnoN, tagged SnoN and the nuclear proteasome belong to l12_skil,
# the trimer to l07_smad7_pai, NCOR1 to l10_ppara and the donor packages
# to l09_spop; each keeps the one policy published with its owner, and
# the free SnoN policy is added there for the second draw this adds. The
# bound complex is declared here and has three draws, so its policy is
# published here with it.
parts: tuple[Component, ...] = (
    SkilRepression(skil=snon, trimer=trimer, held=held, ncor=ncor, loaded=loaded,
                   donor=n.nuclear_donor, tagged=tagged).named("l04b_skil_smad_repression"),
    p.Access(pool=held).named("l04b_smad3_smad4_skil_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, loaded: 0 * U}
