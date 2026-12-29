"""MAR03264. Choose a matrix palmitoleoyl-CoA pulse already
past CPT2. Retain the cis position relative to the methyl end.
Use the n-9 route as an analogy for chain-length preferences,
with LCAD at cis-5 (PMID 10832093 studied the C14 homolog).
Select direct oxidation and ECI1 rearrangement at cis-3.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref
from runs.contributions.l03_c10 import enoyl as target
from runs.contributions.l03_long_chain import LongHydroxyTransfer, LongSplit, sites, lcad
from runs.contributions.l03_oleate import OleateEntry, vlcad
from runs.contributions.l03_oleate_c14 import EnoylIsomerization, active
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


c16 = cell.stock(matrix, "palmitoleoyl_coa", U)
c14 = cell.stock(matrix, "cis_7_tetradecenoyl_coa", U)
c12 = cell.stock(matrix, "cis_5_dodecenoyl_coa", U)
cis = cell.stock(matrix, "cis_3_decenoyl_coa", U)
parts: tuple[Component, ...] = (
    EnoylIsomerization(enzyme=active, cis=cis, trans=target).named("eci1_n7_c10"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (c16, c14, c12, cis)}
# Assume HADHA/B activity extends through the C12 monoene.
# Borrow the C14 dilute rates for these three passages.
for size, donor, shorter in ((16, c16, c14), (14, c14, c12), (12, c12, cis)):
    enoyl, hydroxy, keto = (
        cell.stock(matrix, f"{prefix}_cis_{size - 7}_c{size}_coa", U)
        for prefix in ("trans_2", "hydroxy_3s", "oxo_3")
    )
    start.update({enoyl: 0 * U, hydroxy: 0 * U, keto: 0 * U})
    parts += (
        OleateEntry(active=lcad if size == 12 else vlcad, donor=donor, enoyl=enoyl,
                    oxidized=ref.oxidized, radical=ref.radical).named(f"n7_c{size}_entry"),
        LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                            nad=ref.nad, nadh=ref.nadh).named(f"hadha_n7_c{size}"),
        LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=shorter,
                  c2=ref.acetyl_coa).named(f"hadhb_n7_c{size}"),
    )
# Three C2 units, three NADH and six ETF radicals per C16
# converted to C10. ECI1 supplies ECHS1 without another MCAD turn.
