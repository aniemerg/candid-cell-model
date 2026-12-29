"""Human-GEM MAR05242. Keep the omega-3 chain distinct from
gamma-linolenate. Start from matrix 7Z,10Z,13Z C16. The extra
2E bond in MAR05242 comes from a separate ETF-linked reaction.
PMID 10832093 supports VLCAD for remote unsaturation and human
LCAD for a 5Z C14 analog. Extrapolate to the trienes and assume
no additional selectivity from the two distal cis bonds.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref
from runs.contributions.l03_long_chain import LongHydroxyTransfer, LongSplit, LcadEntry, lcad, sites
from runs.contributions.l03_n3_c12 import cis
from runs.contributions.l03_oleate import OleateEntry, vlcad
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


c16 = cell.stock(matrix, "cis_7_10_13_hexadecatrienoyl_coa", U)
c14 = cell.stock(matrix, "cis_5_8_11_tetradecatrienoyl_coa", U)
start: dict[Stock, Quantity] = {c16: 0 * U, c14: 0 * U}
parts: tuple[Component, ...] = ()
for size, bonds, donor, shorter, entry, enzyme in (
    (16, "7_10_13", c16, c14, OleateEntry, vlcad),
    (14, "5_8_11", c14, cis, LcadEntry, lcad),
):
    enoyl, hydroxy, keto = (
        cell.stock(matrix, f"{prefix}_cis_{bonds}_c{size}_coa", U)
        for prefix in ("trans_2", "hydroxy_3s", "oxo_3")
    )
    start.update({enoyl: 0 * U, hydroxy: 0 * U, keto: 0 * U})
    parts += (
        entry(active=enzyme, donor=donor, enoyl=enoyl, oxidized=ref.oxidized,
              radical=ref.radical).named(f"acyl_dh_n3_c{size}"),
        LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                            nad=ref.nad, nadh=ref.nadh).named(f"hadha_n3_c{size}"),
        LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=shorter,
                  c2=ref.acetyl_coa).named(f"hadhb_n3_c{size}"),
    )
# Compare matched C16 pulses with and without conditional LCAD.
# Two full passages supply ECI1 with C12:3 and release two acetyl-CoA
# at the cost of two free CoA, two NAD+ and four one-electron ETF.
