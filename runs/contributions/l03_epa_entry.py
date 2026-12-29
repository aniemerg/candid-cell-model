"""MAR05376. EPA-CoA reaches the matrix and meets VLCAD as well as LCAD.

Human-GEM MAR05376, gene rule ACADVL and HADHA and HADHB: matrix
(5Z,8Z,11Z,14Z,17Z) C20:5 gives acetyl-CoA and the 3Z C18:5. l03_epa
runs that round and the next, but its only supply was matrix DHA from
l03_dha and its only dehydrogenase was LCAD, which is zero by default.

Two additions. Cytosolic EPA-CoA of l10_elovl2, the pool that ACOT and
ACSL4 of l06_epa already draw on, now passes CPT1, CACT and CPT2 into
that matrix pool. And VLCAD makes the same trans-2 enoyl at a small
fraction of its saturated rate. PMID 10832093 abstract: 5Z esters,
arachidonoyl-CoA among them, are poor VLCAD substrates, with rat
VLCAD at 4% on 5Z C14:1. PMID 11580910 abstract: VLCAD is largely
responsible for cis-5 intermediates in human fibroblasts. EPA itself
was not named in either abstract, so its rate is by analogy.

Another component sees EPA drawn from ER acylation, thioester
cleavage and C22 elongation into acetyl-CoA as cytosolic carnitine
rises, and matrix EPA held back from thioesterase in
l03_acot2_competition when VLCAD and ETF are available. Peroxisomal
use of EPA stays with its own modules. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref
from runs.contributions.l03_dha import epa
from runs.contributions.l03_epa import c20_enoyl
from runs.contributions.l03_n3_c16 import TrieneOxidation
from runs.contributions.l03_oleate import vlcad
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_elovl2 import epa as cytosolic
from runs.contributions.l10_oleoyl import ReversiblePair, carrier, carnitine, coa, cpt1, cpt2, cyt_coa, inner
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class EpaTransfer(ReversiblePair):
    source = (
        "PMC8066319 carnitine shuttle scheme. Borrow both directions "
        "of the l10_oleoyl low-load transfer, as l03_arachidonoyl does "
        "for C20:4. No selectivity assumed and no measured rate."
    )


class WeakEpaEntry(TrieneOxidation):
    source = (
        "PMIDs 10832093 and 11580910. Apply the rat 4% VLCAD "
        "efficiency on 5Z C14:1 to the model VLCAD slope for the 5Z "
        "C20:5 ester, as l03_arachidonoyl does for C20:4."
    )


outer = cell.stock(cytosol, "eicosapentaenoylcarnitine", U)
ester = cell.stock(matrix, "eicosapentaenoylcarnitine", U)
parts: tuple[Component, ...] = (
    EpaTransfer(sites=cpt1, left=cytosolic, cosubstrate=carnitine,
                right=outer, coproduct=cyt_coa).named("l03_cpt1_epa"),
    EpaTransfer(sites=carrier, left=outer, cosubstrate=inner,
                right=ester, coproduct=carnitine).named("l03_cact_epa"),
    EpaTransfer(sites=cpt2, left=ester, cosubstrate=coa,
                right=epa, coproduct=inner).named("l03_cpt2_epa"),
    WeakEpaEntry(enzyme=vlcad, donor=epa, product=c20_enoyl, etf=ref.oxidized,
                 radical=ref.radical).named("l03_vlcad_epa"),
    Access(pool=outer).named("l03_outer_epa_carnitine_access"),
    Access(pool=ester).named("l03_matrix_epa_carnitine_access"),
)
# Cytosolic EPA-CoA keeps its policy in l06_epa and matrix EPA-CoA its
# policy in l03_acot2_competition. Illustrative: pulse cytosolic EPA-CoA
# and compare matrix acetyl-CoA and C22 elongation across carnitine.
start: dict[Stock, Quantity] = {outer: 0 * U, ester: 0 * U}
