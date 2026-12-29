"""Human-GEM MAR02215 RHEA:36516. Select ELOVL1 for C24:0
extension per PMC8094824 Fig 1 and human elongase comparisons
in PMC2973002. Follow the cytosol-facing ER cohort from ELOVL1
or FATP1 through the same HSD17B12, HACD2 and TECR steps. Borrow
their dilute 1 T unit-input scales. Product enters l11_elovl4
without duplicating peroxisomal C26 or assuming transport.

At matched C24 supply vary CERS2 and compare C28 production and
FASN malonyl use. Every completed C26 costs one C24 thioester,
one malonyl and two NADPH. One CO2 and one CoA are released at
condensation. Water and protons buffered.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l05_elovl1 import c24, extend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_elovl4 import chain as c26


steps, initial = extend(26, c24, c26)
parts: tuple[Component, ...] = (
    *steps,
    Access(pool=c24).named("er_lignoceroyl_access"),
)
# The extension helper includes the product already owned by ELOVL4.
start: dict[Stock, Quantity] = {s: q for s, q in initial.items() if s != c26}
