"""MAR05403. n-3 docosapentaenoyl-CoA supplies the C22 enoyl that gives EPA.

Human-GEM MAR05403: matrix 2,7,10,13,16,19 C22:6-CoA is hydrated,
oxidized and split by trifunctional protein to EPA-CoA and acetyl-CoA.
l03_dha runs those steps, but reached this enoyl only from DHA through
LCAD and DECR1, and LCAD is zero by default.

The all-cis 7,10,13,16,19 C22:5 ester (n-3 DPA) gives the same enoyl
in a single dehydrogenation. PMID 10832093 abstract: VLCAD is active
on unsaturated esters whose double bonds lie further from the
thioester, and poor when they start at carbon 4 or 5. A first bond at
carbon 7 falls in the accepted class. DPA itself was not named there,
so this assignment is by analogy.

l10_elovl2 makes DPA-CoA from EPA-CoA in the cytosol for a further
elongation, and l10_delta4 desaturates part of it. Here CPT1, CACT and CPT2 carry it into
the matrix and VLCAD opens it. Another component sees cytosolic DPA
split between C24 elongation and return to EPA, with VLCAD, ETF and
trifunctional protein shared with the other chains and no NADPH spent,
unlike the DHA route. The mitochondrial share of DPA shortening in
human cells is uncertain; peroxisomal use is not modeled here.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref
from runs.contributions.l03_dha import two
from runs.contributions.l03_oleate import OleateEntry, vlcad
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_elovl2 import dpa
from runs.contributions.l10_oleoyl import ReversiblePair, carrier, carnitine, coa, cpt1, cpt2, cyt_coa, inner
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class DpaTransfer(ReversiblePair):
    source = (
        "PMC8066319 carnitine shuttle scheme. Borrow both directions "
        "of the l10_oleoyl low-load transfer. C22 esters are likely "
        "poorer CPT1 substrates than C18, so this probably overstates "
        "entry. No measured rate."
    )


class DpaEntry(OleateEntry):
    source = (
        "PMID 10832093, qualitative, substrate class only. Borrow the "
        "oleate VLCAD coefficient. No C22:5 value was found or fitted."
    )


outer = cell.stock(cytosol, "docosapentaenoyl_n3_carnitine", U)
ester, c22 = (
    cell.stock(matrix, name, U) for name in ("docosapentaenoyl_n3_carnitine", "docosapentaenoyl_n3_coa")
)
parts: tuple[Component, ...] = (
    DpaTransfer(sites=cpt1, left=dpa, cosubstrate=carnitine,
                right=outer, coproduct=cyt_coa).named("l03_cpt1_dpa_n3"),
    DpaTransfer(sites=carrier, left=outer, cosubstrate=inner,
                right=ester, coproduct=carnitine).named("l03_cact_dpa_n3"),
    DpaTransfer(sites=cpt2, left=ester, cosubstrate=coa,
                right=c22, coproduct=inner).named("l03_cpt2_dpa_n3"),
    DpaEntry(active=vlcad, donor=c22, enoyl=two, oxidized=ref.oxidized,
             radical=ref.radical).named("l03_vlcad_dpa_n3"),
    Access(pool=outer).named("l03_outer_dpa_n3_carnitine_access"),
    Access(pool=ester).named("l03_matrix_dpa_n3_carnitine_access"),
    Access(pool=c22).named("l03_matrix_dpa_n3_coa_access"),
)
# Cytosolic DPA-CoA keeps its policy in l10_delta4.
# Illustrative: pulse cytosolic DPA-CoA and compare matrix EPA-CoA with
# C24:5 n-3 as cytosolic carnitine varies.
start: dict[Stock, Quantity] = {outer: 0 * U, ester: 0 * U, c22: 0 * U}
