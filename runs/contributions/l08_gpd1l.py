"""Q8N335, RHEA:11092. PMID 19666841 reports GPD1L activity
in a heterologous cardiac channel system. Restrict the comparison
to soluble substrates and enzyme. No inference of local PKC activity
from bulk glycerol phosphate.

Reuse the GPD1 buffered pH 7 equilibrium ratio of 3.07e-5
(NIST doi:10.1063/1.555939 p.529, 309.70 K). Same chemistry
requires the same equilibrium in this volume. Matching reduction
coefficients of 0.5/(U² T) are an assumption per U of active sites.

At fixed GPD1, add GPD1L to a DHAP and NADH pulse. Follow GPAT4
acylation and LDH competition. Each net DHAP reduction adds one
glycerol phosphate and one NAD+ at the expense of one NADH.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_gpcpd1 import glycerol3p
from runs.contributions.l03_gpd1 import CytosolicGPD1
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_fbp2 import dhap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active = cell.stock(cytosol, "active_gpd1l", U)
route = CytosolicGPD1(active=active, alcohol=glycerol3p, ketone=dhap,
                       oxidized=nad, reduced=nadh).named("gpd1l")
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional soluble enzyme pulse."),
    degradation(active, 0.05 / T, source="Borrow GPD1 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
