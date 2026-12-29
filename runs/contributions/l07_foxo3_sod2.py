"""R-HSA-9617972. FOXO3 at the SOD2 promoter raises matrix MnSOD supply.

Kops 2002 (PMID 12239572) reports that FOXO3a protects quiescent
cells from oxidative stress by directly increasing MnSOD messenger
RNA and protein, through transcriptional activation of the gene.
Quiescent cells lack PKB activity and so keep Forkhead factors
active. The abstract gives no promoter occupancy, rate or fold.

SOD2 (l03_sod2) had one fixed effective supply balancing its
measured hepatocyte lifetime. Make part of that supply respond.
One available nuclear FOXO3 of l04_foxo3 binds a supplied SOD2
element. The occupied element gives an induced message, and that
message scales the one existing supply of resting Mn(III) sites,
up to twofold. No second source is added. The supply still absorbs
translation, matrix import, tetramer assembly and manganese
loading, with manganese taken as not limiting.

More resting sites dismutate matrix superoxide faster. The shared
matrix superoxide pool falls, and peroxide and oxygen rise for the
matrix peroxide routes. New sites enter unacetylated, so the SIRT3
Lys68 cohort of l03_sirt3_sod2 is diluted, not changed.

The PKB input is the existing one: YWHAZ export of l04_foxo3
lowers available FOXO3, so occupancy and induction fall in
growth-factor signalling and rise in quiescence. Each occupied
element withholds one FOXO3 from the catalase, G6PC1, IGFBP1,
CDKN1A and PAX7 inputs.

Assumed. One FOXO3 per element. The twofold ceiling and 0.001 U
midpoint are the borrowed NQO1 response scales. SIRT3 is listed as
a regulator of this event. The cell has matrix SIRT3 and a nuclear
acetyl-FOXO3 state, but no SIRT3 acting on FOXO3, so that input is
unknown here, not zero.

Conditional on a quiescent, oxidant-responsive cohort: the element
starts at zero so the standing cell keeps its balanced SOD2.
Supply 0.001 U and compare superoxide and peroxide at a fixed
radical input with high and low available FOXO3. Count one FOXO3
and one element per occupied state. SOD2 keeps one supply and one
loss. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs import protein_turnover as pt
from runs.contributions import l03_sod2 as sod, transcription as tx, translation as tr
from runs.contributions.l04_foxo3 import foxo3
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_chd6 import NqoSupply
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SodElement(PromoterBinding):
    source = (
        "PMID 12239572 for direct activation. One FOXO3 per element. "
        "Borrow the open-dependent 1/(U T) capture and 2 T residence "
        "used for FOXO3 at G6PC1 in l07_foxo3_g6pc."
    )


class SodOutput(MNTTemplate):
    source = "PMID 12239572, direction only. Borrow the l04_mnt completion share per occupied element."


class SodResponse(NqoSupply):
    source = (
        "Borrow the NQO1 0.001 U half-response and doubling limit for "
        "effective delivery of resting SOD2 sites."
    )


vacant, bound = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "sod2_foxo_element_vacant", "sod2_foxo_element_foxo3",
))
message, inactive = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "sod2_foxo3_induced_mrna", "sod2_foxo3_inactive_mrna",
))
supply, = (p for p in sod.parts if isinstance(p, pt.Synthesis) and p.protein.key == sod.rest.key)
# Available FOXO3 has its one policy in l01_pax7. The vacant element now
# has a second draw from the FOXO4 arm of l04b_sod2_foxo4, which PMID
# 21536589 measures on the same promoter, so its one policy is published
# here with the declaration; that arm writes into the induced message
# below rather than adding a second control. Every other stock declared
# here is drawn by one component. No other control acts on SOD2 supply.
parts: tuple[Component, ...] = (
    SodElement(free=foxo3, vacant=vacant, bound=bound, opened=ac.opened,
               closed=ac.closed).named("l07b_sod2_foxo3_binding"),
    RemodelerAccess(pool=vacant).named("l07b_sod2_foxo_element_access"),
    SodOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=bound, message=message).named("l07b_sod2_foxo3_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_sod2_foxo3_message_decay"),
    SodResponse(supply=supply.produce, message=message).named("l07b_sod2_foxo3_induction"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*sites, *cytosolic)}
