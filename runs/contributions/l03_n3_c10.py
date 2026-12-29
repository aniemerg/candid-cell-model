"""Human-GEM MAR04984. Choose the 2E,7Z geometry arising
from oxidation of cis-7 C10. Follow the direct hydration route
for the resulting C8 monoene to cis-3 C6. ECI1 P42126 then
supplies existing trans-2 C6 without another ETF reduction.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref
from runs.contributions.l03_oleate_c14 import EnoylIsomerization, active
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


c10 = cell.stock(matrix, "cis_7_decenoyl_coa", U)
c8 = cell.stock(matrix, "cis_5_octenoyl_coa", U)
cis = cell.stock(matrix, "cis_3_hexenoyl_coa", U)
parts: tuple[Component, ...] = (
    EnoylIsomerization(enzyme=active, cis=cis, trans=ref.enoyl).named("eci1_n3_c6"),
)
start: dict[Stock, Quantity] = {c10: 0 * U, c8: 0 * U, cis: 0 * U}
# Assume MCAD on both monoenes with the straight-chain dilute
# coefficients. No parallel conjugated diene diversion here.
for size, donor, shorter in ((10, c10, c8), (8, c8, cis)):
    enoyl, hydroxy, keto = (
        cell.stock(matrix, f"{prefix}_cis_{size - 3}_c{size}_coa", U)
        for prefix in ("trans_2", "hydroxy_3s", "oxo_3")
    )
    if size == 10:
        c10_diene = enoyl
    start.update({enoyl: 0 * U, hydroxy: 0 * U, keto: 0 * U})
    parts += (
        ref.C6Entry(active=ref.mcad, donor=donor, enoyl=enoyl, oxidized=ref.oxidized,
                    radical=ref.radical).named(f"mcad_n3_c{size}"),
        ref.MediumChainOxidation(hydratase=ref.echs1, enzyme=ref.hadh, enoyl=enoyl,
                                 hydroxy=hydroxy, keto=keto, oxidized=ref.nad,
                                 reduced=ref.nadh).named(f"n3_c{size}_middle"),
        ref.C6Thiolysis(enzyme=ref.acaa2, c8=keto, free=ref.coa, c6=shorter,
                        c2=ref.acetyl_coa).named(f"acaa2_n3_c{size}"),
    )
# Each diene reaching its shorter monoene costs one free CoA
# and supplies one NADH and one acetyl-CoA for citrate synthesis.
