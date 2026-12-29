"""EGR2 raises the SCD5 desaturase supply through its own element.

R-HSA-9621399: SCD5 gene expression, in Reactome's EGR2 and
SOX10-mediated initiation of Schwann cell myelination. Its reference is
PMID 15836632.

Measured direction. Leblanc 2005 (PMID 15836632, J Neurochem) reports
the regulation of cholesterol and lipid biosynthetic genes by
Egr2/Krox20 during peripheral nerve myelination, the same work behind
the HMGCR element of l07_hmgcr_egr2. It gives a direction in a
myelinating context and no element position, occupancy or fold change
for SCD5, so this element is asserted in the shape Reactome gives.
Jang 2010 (PMID 21044070), cited by the sibling event, places
Egr2/Krox20 on myelin-gene loci generally; nothing here claims a
mapped SCD5 site.

Why the message raises a supply instead of translating. l06_scd5
supplies the ER desaturase through an effective 0.02 U/T production and
insertion flux balanced against a 50 T loss at 1 U enzyme, and that
standing enzyme is what makes oleoyl-CoA for GPAT3 and AGPAT1
acylation, for the PPARgamma-driven AGPAT2 of l07_agpat2_pparg, for
LPEAT2 and for oleoyl-PC formation, while the same file's MBOAT2 arm
shares the pool. A translated product may not also have an effective
supply, and replacing that flux would take the desaturase to zero in
the generic baseline and change every one of those. So the effective
supply keeps its one owner and this element raises it, as the inducible
SIRT1 message does in l07_sirt1_expression and the ELOVL5, PDK4 and
PNPLA2 supplies do in l07_elovl5_pparg, l07_pdk4_pparg and
l07_pnpla2_pparg: at most twofold, half-maximal at 0.001 U message. The
ceiling and the midpoint are borrowed from that pattern and are not
measured for SCD5, and the increment absorbs translation and ER
insertion together. The MBOAT2 supply in the same file is a separate
Synthesis and is untouched.

What another component sees. One nuclear EGR2 of l04_hoxb3, the pool
l01_mpz shares with the MPZ and GJB1 enhancers and with the NAB1 and
NAB2 masking routes, takes a 0.001 U element of its own here, so
occupancy competes with those for the factor. Then more SCD5 converts
more stearoyl-CoA to oleoyl-CoA, which is the donor the glycerolipid
and phospholipid routes draw, and in the same file each oleoyl-CoA
spent on MBOAT2 transfer becomes an oleoyl-PC; so the myelination
programme now reaches the monounsaturated chain supply that membrane
lipid assembly runs on. The desaturase competes with the SCD1
holoenzyme of l11_scd1, which l07_scd_pparg makes from the PPARgamma
element, for the same stearoyl-CoA pool, so two differently regulated
desaturases now meet on one substrate.

Rates. The element takes the open-dependent 1/(U T) encounter and 2 T
residence of the other single sites, the output the small l04_mnt
completion share with processing and export folded into template
arrival, and the message the standard shortening and clearance. The
0.001 U element weight is the figure the other single promoters use and
absorbs this gene's unmeasured Pol II share.

Conditional on a Schwann-cell context: EGR2 is made only where the
SOX10 and Oct6 enhancer of l04_pou3f1 supplies it, and that is
optional, so the element is empty and the desaturase supply sits at its
basal value in the generic baseline. Compare an EGR2 pulse with none,
and follow the message, the desaturase supply, stearoyl- and
oleoyl-CoA with oleoyl-PC, and the EGR2 that MPZ, GJB1 and the HMGCR
element lose. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l06_scd5 as enzyme, transcription as tx, translation as tr
from runs.contributions.l04_hoxb3 import egr2
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_sirt1_expression import SirtSupply
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Egr2DesaturaseSite(PromoterBinding):
    source = (
        "PMID 15836632: Egr2/Krox20 regulates lipid biosynthetic genes "
        "during myelination. One EGR2 per promoter, at the open-dependent "
        "1/(U T) encounter and 2 T residence of the other single sites "
        "here. No affinity or element for SCD5 was found."
    )


class Egr2DesaturaseOutput(MNTTemplate):
    source = (
        "PMID 15836632, direction only. The small l04_mnt completion "
        "share per occupied promoter, with processing and export folded "
        "into template arrival."
    )


class Scd5Supply(SirtSupply):
    source = (
        "PMID 15836632 for direction only. Borrow the twofold limit and "
        "0.001 U message midpoint of the inducible SIRT1 supply. The "
        "increment absorbs translation and ER insertion, and the basal "
        "value absorbs expression outside this element."
    )


vacant, bound = (cell.stock(nucleus, key, U) for key in ("scd5_egr2_vacant", "scd5_egr2"))
message, inactive = (cell.stock(cytosol, key, U) for key in ("scd5_induced_mrna", "scd5_inactive_mrna"))
# Nuclear EGR2 keeps its one policy in l01_mpz and its loss in
# l04_pou3f1. The effective desaturase supply keeps its one owner in
# l06_scd5; this element only scales it, and only SCD5, not the MBOAT2
# supply beside it. The vacant element is drawn by EGR2 capture alone,
# the occupied element by its release alone and the message by its decay.
supply, = (p for p in enzyme.parts if isinstance(p, pt.Synthesis) and p.protein is enzyme.scd5)
parts: tuple[Component, ...] = (
    Egr2DesaturaseSite(free=egr2, vacant=vacant, bound=bound, opened=ac.opened,
                       closed=ac.closed).named("l07_scd5_egr2_site"),
    Egr2DesaturaseOutput(productive=ac.productive, actb=tx.actb_available,
                         aldh2=tx.aldh2_available, available=bound,
                         message=message).named("l07_scd5_egr2_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_scd5_message_decay"),
    Scd5Supply(supply=supply.produce, message=message).named("l07_scd5_egr2_supply"),
)
# 0.001 U of the 1 U background locus weight, as at the other single
# promoters. Element vacant, no message yet.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U, message: 0 * U, inactive: 0 * U}
