"""Human-GEM MAR03279 and MAR03293. Follow matrix linoleoyl-CoA
after import, retaining both cis positions until the C12 ECI1 step.
Use VLCAD on C18 and C16. Assume C14 cis-5,8 can use the same
LCAD cohort as cis-5 C14 (monoene evidence PMID 10832093).
Borrow n-9 dilute coefficients throughout, without fitting T to hours.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref
from runs.contributions.l03_decr1 import c12
from runs.contributions.l03_long_chain import LongHydroxyTransfer, LongSplit, sites, lcad
from runs.contributions.l03_oleate import OleateEntry, vlcad
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


c18 = cell.stock(matrix, "linoleoyl_coa", U)
c16 = cell.stock(matrix, "cis_7_10_hexadecadienoyl_coa", U)
c14 = cell.stock(matrix, "cis_5_8_tetradecadienoyl_coa", U)
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {s: 0 * U for s in (c18, c16, c14)}
for size, donor, shorter in ((18, c18, c16), (16, c16, c14), (14, c14, c12)):
    enoyl, hydroxy, keto = (
        cell.stock(matrix, f"{prefix}_cis_{size - 9}_{size - 6}_c{size}_coa", U)
        for prefix in ("trans_2", "hydroxy_3s", "oxo_3")
    )
    if size == 14:
        c14_enoyl = enoyl
    if size == 16:
        c16_enoyl = enoyl
    start.update({enoyl: 0 * U, hydroxy: 0 * U, keto: 0 * U})
    parts += (
        OleateEntry(active=lcad if size == 14 else vlcad, donor=donor, enoyl=enoyl,
                    oxidized=ref.oxidized, radical=ref.radical).named(f"n6_c{size}_entry"),
        LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                            nad=ref.nad, nadh=ref.nadh).named(f"hadha_n6_c{size}"),
        LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=shorter,
                  c2=ref.acetyl_coa).named(f"hadhb_n6_c{size}"),
    )
# A C18 pulse reaching C12 releases three acetyl-CoA and three NADH,
# reduces six ETF and draws three free CoA before ECI1 rearrangement.
