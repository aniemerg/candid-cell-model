"""MAR05365. Stearidonoyl-CoA (6Z,9Z,12Z,15Z C18:4) shortened in the matrix.

Human-GEM MAR05365, gene rule ACADVL and HADHA and HADHB: matrix
C18:4 n-3 gives acetyl-CoA and 4Z,7Z,10Z,13Z C16:4. l10_stearidonoyl
makes stearidonoyl-CoA from alpha-linolenoyl-CoA in the cytosol and
offered it to elongation only. l03_epa already hydrates, oxidizes and
splits the matching trans-2 C18 enoyl, reached there from EPA through
ECI1, and l03_n3_c16_return carries the C16:4 product on.

Here CPT1, CACT and CPT2 pass stearidonate into the matrix and VLCAD
makes that shared enoyl. Another component sees cytosolic carnitine
supply set how much stearidonoyl-CoA is burnt instead of elongated
toward EPA, and VLCAD, oxidized ETF and trifunctional protein taken
from the other chains. Each C18:4 oxidized once gives one acetyl-CoA,
one NADH and two ETF semiquinones, then needs one NADPH at DECR1.
Relative use of this fatty acid by mitochondria and peroxisomes is
not resolved. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref
from runs.contributions.l03_epa import c18_enoyl
from runs.contributions.l03_oleate import OleateEntry, vlcad
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_oleoyl import ReversiblePair, carrier, carnitine, coa, cpt1, cpt2, cyt_coa, inner
from runs.contributions.l10_stearidonoyl import sda
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class StearidonoylTransfer(ReversiblePair):
    source = (
        "PMC8066319 carnitine shuttle scheme. Borrow both directions "
        "of the l10_oleoyl low-load transfer, as l06_ala_cpt does for "
        "alpha-linolenate. No selectivity for the extra double bond "
        "is assumed. No measured rate."
    )


class StearidonoylEntry(OleateEntry):
    source = (
        "Human-GEM MAR05365 assigns ACADVL. Borrow the oleate VLCAD "
        "coefficient, as l03_gamma_linolenate does for the 6Z C18:3. "
        "No C18:4 value was found or fitted."
    )


outer = cell.stock(cytosol, "stearidonoylcarnitine", U)
ester, c18 = (
    cell.stock(matrix, name, U) for name in ("stearidonoylcarnitine", "stearidonoyl_coa")
)
parts: tuple[Component, ...] = (
    StearidonoylTransfer(sites=cpt1, left=sda, cosubstrate=carnitine,
                         right=outer, coproduct=cyt_coa).named("l03_cpt1_stearidonoyl"),
    StearidonoylTransfer(sites=carrier, left=outer, cosubstrate=inner,
                         right=ester, coproduct=carnitine).named("l03_cact_stearidonoyl"),
    StearidonoylTransfer(sites=cpt2, left=ester, cosubstrate=coa,
                         right=c18, coproduct=inner).named("l03_cpt2_stearidonoyl"),
    StearidonoylEntry(active=vlcad, donor=c18, enoyl=c18_enoyl, oxidized=ref.oxidized,
                      radical=ref.radical).named("l03_vlcad_stearidonoyl"),
    Access(pool=outer).named("l03_outer_stearidonoylcarnitine_access"),
    Access(pool=ester).named("l03_matrix_stearidonoylcarnitine_access"),
    Access(pool=c18).named("l03_matrix_stearidonoyl_coa_access"),
)
# Cytosolic stearidonoyl-CoA keeps its policy in l10_stearidonoyl.
# Illustrative: supply alpha-linolenoyl-CoA and compare C20:4 n-3 with
# matrix acetyl-CoA as cytosolic carnitine varies.
start: dict[Stock, Quantity] = {outer: 0 * U, ester: 0 * U, c18: 0 * U}
