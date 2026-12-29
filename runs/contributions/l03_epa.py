"""Human-GEM MAR05370. Select 3Z,6Z,9Z,12Z,15Z from
5Z,8Z,11Z,14Z,17Z EPA. Assume LCAD accepts EPA like arachidonate
(PMID 10832093). Borrow the C20:4 direct oxidation coefficients.
Use ECI1 before C18 hydration to bypass a second ETF-dependent
entry. Retain all four distal cis bonds.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref, l03_decr1 as red
from runs.contributions.l03_dha import epa
from runs.contributions.l03_long_chain import LongHydroxyTransfer, LongSplit, sites
from runs.contributions.l03_n3_c16_return import c16
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


cis = cell.stock(matrix, "cis_3_6_9_12_15_octadecapentaenoyl_coa", U)
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {cis: 0 * U}
for size, bonds, shorter in ((20, "5_8_11_14_17", cis), (18, "6_9_12_15", c16)):
    enoyl, hydroxy, keto = (
        cell.stock(matrix, f"{prefix}_cis_{bonds}_c{size}_coa", U)
        for prefix in ("trans_2", "hydroxy_3s", "oxo_3")
    )
    if size == 18:
        # Also formed from stearidonoyl-CoA in l03_stearidonoyl.
        c18_enoyl = enoyl
    if size == 20:
        # Also formed by the weak VLCAD entry in l03_epa_entry.
        c20_enoyl = enoyl
    start.update({enoyl: 0 * U, hydroxy: 0 * U, keto: 0 * U})
    entry = (
        red.LcadEntry(active=red.lcad, donor=epa, enoyl=enoyl, oxidized=ref.oxidized,
                      radical=ref.radical)
        if size == 20 else
        red.EnoylIsomerization(enzyme=red.eci1, cis=cis, trans=enoyl)
    )
    parts += (
        entry.named(f"epa_entry_c{size}"),
        LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                            nad=ref.nad, nadh=ref.nadh).named(f"hadha_epa_c{size}"),
        LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=shorter,
                  c2=ref.acetyl_coa).named(f"hadhb_epa_c{size}"),
    )
# EPA to C16 yields two acetyl-CoA, two NADH and two ETF radicals
# before the next NADPH-dependent DECR1 passage.
