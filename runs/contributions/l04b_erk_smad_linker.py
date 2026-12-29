"""Hold TGF-beta activated SMAD2 and SMAD3 in the cytosol after an ERK
linker mark, and follow the two transcriptional outputs that lose material.

Reactome R-HSA-9731111 "MAPK1 and MAPK3 phosphorylate SMAD2 and SMAD3"
(human release 99, in R-HSA-2173795 Downregulation of SMAD2/3:SMAD4
transcriptional activity). The annotated reaction takes SMAD2,3 and ATP
in the cytosol to p-S250-SMAD2 / p-S208-SMAD3 and ADP, catalysed by
p-T,Y MAPK dimers, i.e. activation-loop phosphorylated ERK1 (MAPK3,
P27361) and ERK2 (MAPK1, P28482). Sites are in the linker that joins the
MH1 DNA-binding and MH2 transactivation domains.

Measured and reported context. PMID 10197981 (Kretzschmar et al., Genes
Dev 1999) mapped the SMAD2 linker sites (T220, S245, S250, S255) and
showed in Ras-transformed and EGF-stimulated mammalian epithelial cells
that ERK-dependent linker phosphorylation blocks TGF-beta-induced
nuclear accumulation of SMAD2, i.e. cytosolic retention rather than loss
of C-terminal activation. PMID 16156666 (Matsuura et al., Biochemistry
2005) identified the SMAD3 linker sites by in vitro ERK phosphorylation
and mapping, with S208 the most prominent. Neither gives a kcat or a Km,
so every rate below is borrowed or assumed, not measured.

Choice of molecular form, and the ambiguity it resolves. Reactome lists
the unphosphorylated SMAD2,3 set as input, which leaves the functional
consequence unexpressed: a mark on free SMAD2 that only withholds it
from receptor phosphorylation is already represented in this cell by the
MINK1 pT324 exclusion in l11_mink1, with a different kinase and site.
The retention Kretzschmar et al. measured is of the TGF-beta-activated
protein, so the substrates here are the two C-terminally phosphorylated,
import-competent cytosolic species that already exist in the cell:
l10_tgfbr1.bound (smad2_smad4) and l07_smad7_pai.dual (smad3_dual_p).
This is a deliberate narrowing of the annotated input, recorded here as
such. The nuclear CDK8/9 linker mark of the SMAD3:SMAD4 trimer at T179
in l09_smad_linker is a separate site, compartment and kinase, and is not
touched.

Context dependence, and the opposite sign reported for SERPINE1. The
whole effect is conditional on activation-loop phosphorylated ERK, which
this cell produces from MEK1 and removes with DUSP7 in l10_dusp7 (ERK2)
and l06_mapk3 (ERK1); at zero active ERK nothing happens here. With
growth factor or Ras input the mark grows. PMID 27153775 (Rostam et al.,
Cell Signal 2016, human vascular smooth muscle) and PMID 29577978
(Talati et al., Cell Signal 2018, keratinocytes) report the opposite
sign in their settings: linker phosphorylation was required for
TGF-beta-driven expression of glycosaminoglycan synthesizing enzymes and
of PAI-1/SERPINE1. This module implements the retention branch that
Reactome annotates; `activity` is the single replaceable handle, and a
cell type where the mark is permissive or activating would set it near
zero here and add a weighted entry step instead. The activating SMAD2 S8
mark by MAPK3 noted in the same Reactome summary is not modelled.

What is accounted for. One phosphate per marked monomer: one S250 per
SMAD2:SMAD4 pair and one S208 per SMAD3 monomer, charged as one ATP to
ADP each. The kinase pools are read and retained. The retained pair
keeps its SMAD4 and both C-terminal phosphates, so release returns it
intact and no SMAD4 is freed or re-marked. `removal` is an effective
first-order reversal that absorbs the SCP1-3 (CTDSP1, CTDSP2, CTDSPL)
linker phosphatases of PMID 17085434 (Sapkota et al., J Biol Chem 2006),
whose abundance and compartment this cell does not yet model; it is the
one fixed effective rate here and the obvious next thing to replace with
an enzyme of its own.

What another component sees. The SMAD2 arm lowers l10_tgfbr1.bound, so
l07_rbpms imports less into nuclear_smad2_smad4 and the RBPMS-sensitive
reporter loses occupancy and RNA, while l02_ranbp3 has less nuclear pair
to dephosphorylate and export. The SMAD3 arm lowers smad3_dual_p, so
l07_smad7_pai forms fewer smad3_smad4_trimer and SERPINE1 occupancy and
RNA fall. Both pools already carry one allocation policy elsewhere
(l07_rbpms smad2_pair_access, l07_eid2 eid2_access_2); none is added.

Compare an equal active TGFBR1 pulse at zero active ERK against one with
the l10_dusp7 and l06_mapk3 pools driven up, and follow smad_reporter_rna,
serpine1_smad3_smad4 and the two retained stocks. This is an illustrative
run, not a prediction of the size of the repression.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_mapk3 import active as erk1_active
from runs.contributions.l07_smad7_pai import dual as smad3_dual
from runs.contributions.l10_dusp7 import active as erk2_active
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_tgfbr1 import bound as smad2_pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LinkerRetention(Component):
    """One linker phosphate excludes the activated SMAD from its next step."""

    source = (
        "PMID 10197981 and PMID 16156666 give sites and the retention "
        "phenotype but no rate constants. Borrow the 1/(U^2 T) transfer "
        "scale used for the SMAD2 C-terminal marks in l10_tgfbr1 and for "
        "ERK marking of SYN1 in l06_mapk3, with ERK1 and ERK2 taken as "
        "equally competent as in l06_mapk3. Borrow 2 T mean persistence "
        "of the mark from the MINK1 pT324 mark in l11_mink1. Both are "
        "assumed, dilute, unsaturated scales at unit inputs."
    )
    erk1: Stock = reads_amount(U)
    erk2: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.5 / T, nonnegative=True)
    mark = cycle(
        rate=activity * (erk1 + erk2) * substrate * atp,
        per_cycle=[move(1, substrate, marked), move(1, atp, adp)], publish_extent=True,
    )
    restore = cycle(
        rate=removal * marked,
        per_cycle=[move(1, marked, substrate), form(1, pi)], publish_extent=True,
    )


class SmadThreeLinkerRetention(LinkerRetention):
    source = (
        "PMID 16156666 reports S208 as the most prominent ERK site in the "
        "SMAD3 linker, but gives no rate relative to SMAD2 S250, so the "
        "same transfer and reversal scales are assumed for both arms. "
        "The SMAD3 monomer carries no SMAD4 yet, so exclusion acts on "
        "l07_smad7_pai trimer formation rather than on nuclear import."
    )


retained_pair = cell.stock(cytosol, "p_s250_smad2_smad4", U)
retained_smad3 = cell.stock(cytosol, "p_s208_smad3_dual_p", U)
parts: tuple[Component, ...] = (
    LinkerRetention(
        erk1=erk1_active, erk2=erk2_active, substrate=smad2_pair, marked=retained_pair,
        atp=atp_c, adp=adp_c, pi=phosphate_c,
    ).named("l04b_erk_smad2_linker"),
    SmadThreeLinkerRetention(
        erk1=erk1_active, erk2=erk2_active, substrate=smad3_dual, marked=retained_smad3,
        atp=atp_c, adp=adp_c, pi=phosphate_c,
    ).named("l04b_erk_smad3_linker"),
)
# Both retained forms start absent, before any receptor or ERK input.
start: dict[Stock, Quantity] = {retained_pair: 0 * U, retained_smad3: 0 * U}
