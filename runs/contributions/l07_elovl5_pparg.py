"""ELOVL5 from a PPARG2:RXRA element with ASCOM, raising elongase supply.

R-HSA-9854142 puts ELOVL5 among the PPARG target genes stimulated by
the PPARG2:RXRA:MLL4,(MLL3)-ASCOM complex, citing PMID 27806304 and
listing ASH2L, DPY30, KDM6A, MED1 and MED10 as regulators without
stoichiometry.

Measured, mouse liver, mechanism for the whole family. Kim 2016 (PMID
27806304, Cell Reports) reports that MLL4/KMT2D directs
overnutrition-induced murine hepatic steatosis through its coactivator
function for PPARgamma2: overnutrition facilitates MLL4 recruitment to
PPARgamma2 steatotic target genes and their transactivation via H3
lysine 4 methylation, because PPARgamma2 phosphorylated by
overnutrition-activated ABL1 kinase interacts with MLL4 more strongly.
It also makes Pparg2 itself a target of that axis. Direction and
mechanism are measured in mouse; no element, occupancy or fold change
for ELOVL5 is taken, and the hepatic context is borrowed for the one
PPARgamma2 cohort this cell has.

Two parts of that axis are deliberately not built, and are unknown
rather than zero. ABL1 has no stock anywhere in this cell, so the
phosphorylated receptor state that strengthens the MLL4 interaction
cannot be a condition here; the factory's plain capture of one
assembled complex absorbs it, which means this element responds to
PPARgamma2 supply alone and not to overnutrition. And the H3K4
methylation through which Kim 2016 says transactivation happens is not
assigned at the element: the ACSL1 factory states that explicitly, and
the shared H3K4 me0, me1 and me2 pools of l07_kmt2a are drawn by four
methyltransferase modules already without a sharing policy on the
nucleosome states, so adding element-local transfer should wait until
that policy has an owner. The held complex is still withheld from
enhancer methylation in l07_kmt2d and l07_kmt2c while it sits here, so
the cost of recruitment is counted even though the local benefit is
not.

Reuse rather than rebuild. Call the PPARgamma target factory of
l04_acsl1_pparg with the ELOVL5 label, so the element, the
PPARgamma2:RXRalpha occupancy of l04_pparg_rxra, the one held KMT2D or
KMT2C WRAD complex standing for the ASCOM core, the single productive
state, the message and its decay keep the ACSL1 form and rates: 0.001
U element weight, 1/(U T) entry and 0.5/T escape for the pair, 1/(U T)
capture and 0.5/T release for one assembled complex, and the MNT
completion weight per element holding ASCOM.

Why the message raises a supply instead of translating. ELOVL5 in
l10_elovl5 is supplied by an effective 0.1 U/T maturation flux that
absorbs its basal transcription, translation and ER insertion, and six
other modules depend on the 1 U standing enzyme it holds: adrenoyl-CoA
formation here, the C18 condensation to DGLA in l10_dgla, and the
routes in l05_adrenoyl, l05_gondoate, l10_elovl2 and l10_docosatriene.
Replacing that flux with a translation would take the enzyme to zero
in the generic baseline, where no PPARgamma2 is supplied, and would
silently change all six. So the effective supply keeps its one owner
and this element raises it, as the inducible SIRT1 message does in
l07_sirt1_expression and the FASN apo dimer supply in l07_med17: at
most twofold, half-maximal at 0.001 U message. The twofold ceiling and
the midpoint are borrowed from that pattern, not measured for ELOVL5,
and the increment absorbs translation, folding and ER insertion
together. No second flux and no second owner.

What another component sees. The element draws the one
PPARgamma2:RXRalpha pair, competing with the ADIPOQ, AGPAT2, ANGPTL4,
CEBPA and ACSL1 elements, the ELOVL3 cohort of l10_pparg and NCOR1
capture, and for the RXRalpha pool of l10_fxr_p160; it holds one
assembled KMT2D or KMT2C complex away from enhancer H3K4 methylation.
Then more ELOVL5 extends more C20:4 n-6 from FADS1 to adrenoyl-CoA and
more gamma-linolenoyl-CoA to DGLA, each condensation spending one
malonyl-CoA against FASN demand and two NADPH across the reductases,
releasing one CO2 and one CoA. So a PPARgamma2 pulse now reaches
polyunsaturated chain elongation and, through DGLA and FADS1,
arachidonate.

Conditional on an adipocyte or overnourished hepatocyte context:
PPARgamma2 supply, free KMT2D and free KMT2C are optional pulses in
their owners, so the element is empty and the supply sits at its basal
value in the generic baseline. Compare a PPARgamma2 pulse at low and
high assembled KMT2D, and follow the message, the elongase supply,
adrenoyl-CoA and DGLA, malonyl-CoA and NADPH, and the pair and WRAD
complexes the other elements lose. Implemented and parsed only, not
run.
"""
from cellmodel import Component, Quantity, Stock
from runs import protein_turnover as pt
from runs.contributions import l04_acsl1_pparg as ascom, l10_elovl5 as elo
from runs.contributions.l07_sirt1_expression import SirtSupply


class Elovl5Supply(SirtSupply):
    source = (
        "PMID 27806304 for direction only. Borrow the twofold limit and "
        "0.001 U message midpoint of the inducible SIRT1 supply. The "
        "increment absorbs translation, folding and ER insertion, and "
        "the basal value absorbs expression outside this element."
    )


# Element, pair occupancy, held ASCOM core, both outputs, the message,
# its decay and the one policy on the occupied element come from the
# ACSL1 factory with the ELOVL5 label.
promoter, amounts, message = ascom.ascom_message("elovl5")
# The effective ELOVL5 supply keeps its one owner in l10_elovl5; this
# element only scales it. The message is drawn by its decay alone.
supply, = (p for p in elo.parts if isinstance(p, pt.Synthesis) and p.protein is elo.active)
parts: tuple[Component, ...] = (
    *promoter,
    Elovl5Supply(supply=supply.produce, message=message).named("l07_elovl5_pparg_supply"),
)
start: dict[Stock, Quantity] = dict(amounts)
