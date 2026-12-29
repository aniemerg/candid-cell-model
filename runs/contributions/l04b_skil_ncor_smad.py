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

What is accounted for. One SKIL per trimer, one NCOR1 per bound trimer,
and one ubiquitin package per committed SKIL. The trimer is returned
intact when SKIL detaches or is committed, keeping its one SMAD4 and
four phosphates, and NCOR1 is returned intact when it unloads. Only
SKIL leaves as material: committed SKIL carries one nuclear ubiquitin
donor equivalent from l09_spop into the shared nuclear proteasome of
l09_spop.nuclear_slots and comes out as peptide equivalents, so nuclear
proteasome capacity is the shared quantity this spends. NCOR1 is
sequestered, never consumed.

What the fixed and effective terms absorb. `commit` is an effective
second-order rate standing in for the nuclear SMAD2-SMURF2 ligase
complex of PMID 11389444 and the APC/C route reported for SnoN, neither
of which has a nuclear abundance in this cell; the obvious replacement
is a nuclear SMURF2 stock with its own owner. The constant SKIL supply
absorbs TGF-beta-induced SKIL transcription, the second half of the
negative feedback in PMID 10531062, which no gene model here provides;
1 U steady SKIL is illustrative, not measured. Because the commit step
runs off the SMAD-bound complex only, free SKIL is lost no faster than
its basal turnover until a trimer appears, which is the direction the
SMAD2/3-to-SKI/SKIL ratio dependence in the Reactome summary describes.

Which free partner becomes limiting, and who sees it. Free NCOR1
(l10_ppara.available_ncor1) is the shared one: l07_setd5, l04_rbpj_ncor,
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

Compare an equal TGFBR1 pulse with SKIL supply on and off, and at zero
against positive NCOR1, following serpine1_smad3_smad4, smad7_mrna,
free nuclear proteasome capacity and skil_peptide_equivalents. Implemented
and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_spop as n, l09_turnover as p
from runs.contributions.l07_smad7_pai import trimer
from runs.contributions.l09_erad import Delivery
from runs.contributions.l10_ppara import ncor
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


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


skil, held, loaded, tagged, occupied, products = tuple(cell.stock(nucleus, key, U) for key in (
    "free_skil", "smad3_smad4_skil", "smad3_smad4_skil_ncor1",
    "tagged_skil", "proteasome_skil", "skil_peptide_equivalents",
))
# The trimer, NCOR1, the nuclear donor and the nuclear proteasome each
# carry one policy with their owners. Free SKIL is drawn by its own loss
# and by binding, and the bound complex by three draws, so the policies
# for the two stocks declared here are published here with them.
parts: tuple[Component, ...] = (
    SkilRepression(skil=skil, trimer=trimer, held=held, ncor=ncor, loaded=loaded,
                   donor=n.nuclear_donor, tagged=tagged).named("l04b_skil_smad_repression"),
    Delivery(extracted=tagged, available=n.nuclear_slots, occupied=occupied).named("l04b_deliver_skil"),
    p.Process(bound=occupied, free=n.nuclear_slots, products=products).named("l04b_process_skil"),
    p.Access(pool=skil).named("l04b_free_skil_access"),
    p.Access(pool=held).named("l04b_smad3_smad4_skil_access"),
    synthesis(skil, 0.05 * U / T, source="Assume balanced nuclear supply at 1 U before stimulation."),
    degradation(skil, 0.05 / T, source="Assume a 20 T basal lifetime, as for other nuclear regulators here."),
)
start: dict[Stock, Quantity] = {
    skil: 1 * U, held: 0 * U, loaded: 0 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
