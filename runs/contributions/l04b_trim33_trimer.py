"""Hold nuclear TRIM33 on the SMAD3:SMAD4 heterotrimer, then break the
trimer by monoubiquitinating its SMAD4.

Reactome R-HSA-870538 "TRIM33 (Ectodermin) binds SMAD heterotrimer in the
nucleus" (human release 99, in R-HSA-2173795), whose annotated input is
nuclear TRIM33 plus p-2S-SMAD2,3:SMAD4, described in the event as SMAD4
with two phosphorylated R-SMADs, and whose output is the
p-SMAD2,3:SMAD4:TRIM33 complex. The transfer that follows is R-HSA-870477.

Why this substrate. l09_trim33 already runs the TRIM33/USP9X cycle on the
1:1 nuclear SMAD2:SMAD4 pair of l07_rbpms, but it folds the binding step
into one third-order rate, so no TRIM33 is ever held and the complex of
this event does not exist anywhere in the cell. The SMAD3:SMAD4 trimer of
l07_smad7_pai is the member of the annotated input set that l09_trim33
does not touch, and it is also the form the event describes literally:
two phospho-R-SMADs and one SMAD4. Taking that form here adds the
binding step and its sequestration without duplicating the SMAD2 arm.

Measured context, qualitative. PMID 15820681 (Dupont et al., Cell 2005)
identified Ectodermin/TRIM33 as a SMAD4 ubiquitin ligase restricting
TGF-beta responses in Xenopus and in human cells. PMID 19135894 (Dupont
et al., Cell 2009) showed TRIM33 monoubiquitinates SMAD4 on K519 and
that this modification interferes with association of phosphorylated
SMAD2, with USP9X reversing it, which is the dissociation modelled here.
PMID 16751102 (He et al., Cell 2006) reads the same contact differently:
TIF1gamma bound to phospho-SMAD2/3 supports a hematopoietic branch
distinct from SMAD4, so the complex is not only a step toward SMAD4
ubiquitination. This module implements the annotated outcome, and that
alternative reading is the reason the docked state is a stock of its own
rather than an intermediate hidden in one rate: a run that follows He et
al. would give the docked complex its own output instead. None of the
three papers reports an affinity, a rate or an occupancy, so the three
constants are borrowed from the SMAD2 arm and from nuclear contacts here.

What is accounted for. One TRIM33 per trimer and one ubiquitin per
SMAD4. The ligase is read, held while docked and returned at transfer,
so none is consumed. The trimer's two phospho-SMAD3 and four phosphates
leave as two cytosolic smad3_dual_p, lumping nuclear release and export
exactly as l09_trim33 lumps the separated SMAD2; the ubiquitin comes
from a charged nuclear UBE2D1 of l09_ube2d1, which returns to the free
site pool, and the modified SMAD4 enters the same nuclear_monoub_smad4
stock that l09_smad4_exit carries out and l09_trim33 hands to USP9X, so
one SMAD4 returns to the shared pool after deubiquitination. Nothing new
is created or destroyed here, and the module declares no supply or loss:
TRIM33's one owner stays l09_trim33.

Which free partner becomes limiting, and who sees it. Free nuclear
TRIM33 (l09_trim33.active_trim33, held at 0.5 U by its owner) is the
one: it is sequestered for the lifetime of the docked complex, so the
SMAD2:SMAD4 arm in l09_trim33 loses ligase to this arm and the SMAD4
monoubiquitination there slows. Its one allocation policy is added with
its declaration in l09_trim33 for the draw this adds. On the substrate
side the trimer is limiting, and the reactions that see it are the ones
already competing for it: the SERPINE1 footprint and the SMAD7 SBE
induction in l07_smad7_pai and l07_ski_smad7, the CDK8/9 linker mark in
l09_smad_linker, PARP1 in l07_parp1_smad, SnoN in l04b_skil_ncor_smad and
the PPM1A reset in l07_smad3_reset. Unlike those, this one does not
return the trimer: it returns its parts, so SMAD4 leaves the nucleus and
the two SMAD3 have to be re-phosphorylated by an active receptor to
rebuild a trimer, which is how the event terminates the response.

Compare an equal TGFBR1 pulse with and without nuclear TRIM33 supply,
following serpine1_smad3_smad4, smad7_mrna, nuclear_monoub_smad4, free
charged UBE2D1 and the SMAD4 available to SMAD1 in l07_smad. Implemented
and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_smad7_pai import dual, trimer
from runs.contributions.l09_trim33 import active, exiting
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2d1 import charged, site
from runs.nuclear_inventory import cell, nucleus


class EctoderminTrimerContact(Component):
    source = (
        "PMID 15820681, PMID 19135894 and PMID 16751102 give the contact "
        "and the K519 modification but no constants. Borrow the 1/(U T) "
        "docking and 2 T escape used for nuclear ligase contacts in "
        "l09_smurf2_skil and l07_parp1_smad, and the l09_trim33 unit "
        "transfer at unit charged donor, here as one 1/(U T) step on the "
        "docked complex rather than one third-order step. Assume the "
        "trimer binds one TRIM33 regardless of which R-SMAD it holds."
    )
    ligase: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * ligase * trimer,
                 per_cycle=[move(1, trimer, docked), spend(1, ligase)], publish_extent=True)
    unbind = cycle(rate=escape * docked,
                   per_cycle=[move(1, docked, trimer), form(1, ligase)])
    separate = cycle(
        rate=transfer * docked * donor,
        per_cycle=[spend(1, docked), move(1, donor, discharged), form(1, ligase),
                   form(2, released), form(1, modified)], publish_extent=True,
    )


docked = cell.stock(nucleus, "trim33_smad3_smad4_trimer", U)
# The trimer, both UBE2D1 states, cytosolic smad3_dual_p and the nuclear
# monoubiquitinated SMAD4 each keep the one policy published with their
# owners; free TRIM33 gains its policy with its declaration in l09_trim33
# for the draw this adds. The docked complex is declared here and has two
# draws, so its policy is published here with it.
parts: tuple[Component, ...] = (
    EctoderminTrimerContact(ligase=active, trimer=trimer, docked=docked, donor=charged,
                            discharged=site, released=dual,
                            modified=exiting).named("l04b_trim33_trimer_contact"),
    Access(pool=docked).named("l04b_trim33_trimer_access"),
)
start: dict[Stock, Quantity] = {docked: 0 * U}
