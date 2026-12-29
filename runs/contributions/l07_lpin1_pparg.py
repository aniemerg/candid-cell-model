"""LPIN1 from a PPARG:RXRA element with ASCOM, draining PA to DAG.

R-HSA-9859334 puts LPIN1 among the PPARG target genes stimulated by
the PPARG:RXRA:MLL4,(MLL3)-ASCOM complex, citing PMIDs 16380219 and
18697866 and listing ASH2L, DPY30, KDM6A, MED1 and MED10 as regulators
without stoichiometry.

Measured, human. Perera 2006 (PMID 16380219, Gene) reduced PPARgamma
with an antisense oligonucleotide in primary human adipocytes before
induction and found 278 significantly down-regulated genes, with a
documented PPRE upstream of eight of them and PPARgamma binding
confirmed by chromatin immunoprecipitation. Yao-Borengasser 2008 (PMID
18697866, J Clin Endocrinol Metab) names lipin-beta, the lipin-1beta
variant of this gene, among the PPARgamma-responsive genes whose
expression in human subcutaneous adipose correlated with PPARgamma,
and reports it falling when SCD1 was knocked down. Neither abstract
places a PPRE on LPIN1 itself or gives a fold change, so the element
is asserted in the shape Reactome gives and no weight is taken from
them. The two variants, lipin-1alpha and lipin-1beta, are not
separated here: one translated cohort stands for both, which is what
the catalytic assignment below also assumes.

Measured, for the reaction. Donkor 2007 (PMID 17158099, J Biol Chem)
showed that all three mammalian lipins act as phosphatidate
phosphatases with distinct tissue expression patterns. The l11_lpin2
form is therefore the right one for lipin 1, and its own rate note
already says it borrows lipin 1 dilute turnover, so using that class
here returns the borrowed value to the paralog it came from rather
than inventing a new one.

A caveat worth keeping. Donkor 2008 (PMID 17925338, same group, J Clin
Endocrinol Metab) found adipose lipin-1 expression correlated with
PPARalpha expression in healthy young men, and Manmontri 2008 (PMID
18245816) found glucocorticoids and cyclic AMP raising hepatic lipin-1
with insulin acting against them. So this one PPARgamma element
carries a supply that several inputs share in a real cell, and it
overstates the PPARgamma share accordingly. The other inputs are
unknown here, not zero.

Reuse rather than rebuild. Call the PPARgamma target factory of
l04_acsl1_pparg with the LPIN1 label, so the element, the
PPARgamma2:RXRalpha occupancy of l04_pparg_rxra, the one held KMT2D or
KMT2C WRAD complex standing for the ASCOM core, the single productive
state, the message and its decay keep the ACSL1 form and rates: 0.001
U element weight, 1/(U T) entry and 0.5/T escape for the pair, 1/(U T)
capture and 0.5/T release for one assembled complex, and the MNT
completion weight per element holding ASCOM. Assume 20 T for the
membrane-associated enzyme, as l11_lpin2 and l11_lpin3 do, and no
effective supply beside the translation.

What another component sees. The element draws the one
PPARgamma2:RXRalpha pair, competing with the ADIPOQ, AGPAT2, ANGPTL4,
CEBPA, ELOVL5, FABP4 and ACSL1 elements and the ELOVL3 cohort of
l10_pparg, and holds one assembled KMT2D or KMT2C complex away from
enhancer H3K4 methylation; the message draws the shared ribosome pool.
Then lipin 1 competes with lipin 2 and lipin 3 for the same dioleoyl
PA of l03_gpat3, under the 2/T mobilization ceiling that l11_lpin3
brings with it, and feeds the same ER diacylglycerol pool that CEPT1
draws. So a PPARgamma2 pulse now drains PA to DAG on the same pool
that PPARgamma-driven AGPAT2 in l07_agpat2_pparg fills from 1-oleoyl
LPA and oleoyl-CoA: one receptor state drives both the supply and the
removal of PA, and which way the pool moves is a result, not an
assumption. Each conversion releases one free phosphate to the shared
cytosolic pool and keeps the glycerol backbone.

Conditional on an adipocyte context: PPARgamma2 supply, free KMT2D and
free KMT2C are optional pulses in their owners, so no lipin 1 is made
in the generic baseline, where lipin 2 and lipin 3 also sit at zero.
Compare a PPARgamma2 pulse at low and high assembled KMT2D, and follow
the message, the enzyme, PA and DAG, the phosphate released, and the
pair and WRAD complexes the other elements lose. Implemented and
parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions import l04_acsl1_pparg as ascom, l11_lpin2 as lp, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LipinOne(lp.LipinTwo):
    source = (
        "PMID 17158099: all three mammalian lipins are phosphatidate "
        "phosphatases. Keep the l11_lpin2 form and rates unchanged, "
        "which returns its borrowed lipin 1 turnover of 1/T at unit "
        "substrate and saturating Mg to lipin 1 itself, with a 1 U Mg "
        "half response and buffered water. One cohort for both variants."
    )


# Element, pair occupancy, held ASCOM core, both outputs, the message,
# its decay and the one policy on the occupied element come from the
# ACSL1 factory with the LPIN1 label.
promoter, amounts, message = ascom.ascom_message("lpin1")
engaged = cell.stock(cytosol, "lpin1_ribosomes", U)
active = cell.stock(cytosol, "er_associated_lpin1", U)
# The message is drawn only by its decay and the enzyme only by its
# loss, so neither needs a policy. Dioleoyl PA keeps the class-level
# share that l11_lpin3 brings with it; magnesium is read and not spent;
# DAG and phosphate are only formed here.
parts: tuple[Component, ...] = (
    *promoter,
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=active).named("l07_translate_lpin1"),
    pt.degradation(active, 0.05 / T,
                   source="Borrow the LPIN2 and LPIN3 membrane lifetime of 20 T."),
    LipinOne(enzyme=active, magnesium=lp.mg_in, substrate=lp.pa, product=lp.dag,
             pi=lp.phosphate_c).named("l07_lpin1_phosphatase"),
)
# No ribosomes engaged and no enzyme at the membrane at the start.
start: dict[Stock, Quantity] = {**amounts, engaged: 0 * U, active: 0 * U}
