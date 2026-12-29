"""Human-GEM MAR02190. Select ELOVL6 for C16:0 based on human
HEK293T membrane comparisons in PMC2973002. Use cytosolic substrates
on the ER surface. ACACA supplies malonyl-CoA. The C18 keto product
enters l12_hsd17b12 then HACD2 and l05_tecr, distinct from matrix
beta oxidation. Buffer protons, release one CO2 and one CoA.

At equal palmitoyl input vary ELOVL6 and compare carnitine loading,
FASN flux and stearoyl delivery to SCD5. Each condensation balances
16 + 3 carbons against 18 + 1 and preserves two CoA groups. Both
reductions draw separately from NADPH downstream.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l10_pparg import StearoylExtension, coa, gas, malonyl
from runs.contributions.l12_hsd17b12 import keto
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PalmitoylExtension(StearoylExtension):
    source = (
        "Borrow ELOVL3 dilute activity 1/(U² T) for C16:0 and existing "
        "palmitoyl and malonyl allocation. No relative abundance inferred."
    )


# Arrival is owned by the SREBP1-dependent translation in l07_elovl6_sre.
# It replaces the former zero-rate optional supply. The cohort still starts absent.
active = cell.stock(cytosol, "er_active_elovl6", U)
parts: tuple[Component, ...] = (
    PalmitoylExtension(enzyme=active, chain=acyl_c, extender=malonyl,
                       product=keto, cofactor=coa, gas=gas),
    degradation(active, 0.1 / T, source="Borrow ELOVL3 illustrative active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
