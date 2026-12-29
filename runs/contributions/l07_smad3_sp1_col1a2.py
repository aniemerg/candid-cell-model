"""Sp1-bound SMAD3:SMAD4 recruits p300 to the COL1A2 promoter.

R-HSA-9733207. PMID 11007770 (J Biol Chem 2000) reports synergy
of Sp1 with Smad3/Smad4 in TGF-beta stimulation of COL1A2
transcription. PMID 16319104 (fibroblasts) reports
phosphorylated Smad3 with Sp1 and p300. The Reactome summation adds
that SMAD2 interferes with SMAD3 at this promoter and that YBX1 can
block p300 recruitment. Only titles and that summation were used.
No rate, fold change or stoichiometry is taken from them.

Reuse the Sp1:SMAD3:SMAD4 complex of l07_smad_sp1_p15, so Sp1
contact is not built twice, the COL1A2 site of l07_fli1 and free
p300. The complex binds the site, then takes one p300. Only the
p300-bound state has output, at the twofold weight assumed for
c-MYB, into the same mature COL1A2 message. Occupancy excludes
FLI1 and c-MYB as an allocation limit, without claiming overlapping
motifs. SMAD2 interference and YBX1 are not included. Contacts use
borrowed 1/(U T) association and 2 T residence. No acetyl-CoA is
charged, since no acetylation target is resolved here.

The promoter cohort is supplied only in a fibroblast comparison
and Sp1 is optional, so this stays conditional. Compare a TGFBR1
pulse with and without Sp1 at matched FLI1. Follow COL1A2 message
into ER entry with COL1A1 and procollagen assembly, p300 left for
RUNX3, TAp63 and AUTS2, and Sp1:SMAD complex left for CDKN2B.
Count one site, one Sp1, two SMAD3 with four phosphates and one
SMAD4 per bound state, plus one p300 when recruited.
Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l02_myb_col1a2 as col, l07_smad_sp1_p15 as sp
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.nuclear_inventory import cell, nucleus


class CollagenSmadSite(PromoterBinding):
    source = "PMID 11007770 for direction. Borrow AFP accessibility, 1 T association and 2 T residence."


class CollagenCoactivator(NucleosomeContact):
    source = "PMID 16319104 for membership. Assume 1/(U T) p300 capture and 2 T residence."


class CollagenSmadOutput(col.CollagenMybOutput):
    source = "Assume the twofold weight used for c-MYB relative to the free promoter. No measured fold."


primed, active = (cell.stock(nucleus, key, U) for key in (
    "col1a2_sp1_smad3_smad4", "col1a2_sp1_smad3_smad4_ep300",
))
parts: tuple[Component, ...] = (
    CollagenSmadSite(free=sp.joint["smad3_smad4"], vacant=col.site, bound=primed, opened=col.ac.opened,
                     closed=col.ac.closed).named("l07_col1a2_sp1_smad3_contact"),
    col.RemodelerAccess(pool=primed).named("l07_col1a2_sp1_smad3_access"),
    CollagenCoactivator(reader=p300, free=primed, bound=active).named("l07_col1a2_ep300_contact"),
    CollagenSmadOutput(productive=col.ac.productive, actb=col.tx.actb_available,
                       aldh2=col.tx.aldh2_available, occupied=active,
                       message=col.second[1]).named("l07_col1a2_sp1_smad3_output"),
)
start: dict[Stock, Quantity] = {primed: 0 * U, active: 0 * U}
