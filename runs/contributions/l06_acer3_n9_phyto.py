"""Human-GEM 2.2.0 MAR20081 (CC BY 4.0), RHEA:45365.
At matched ER ACER3 compare SGPL1 phosphoethanolamine supply
from the C20:1 branch across DEGS2 partition fractions. One
free 11Z C20 per phytosphingosine delivered. Share the existing
C20:4 dilute cleavage coefficient, pending relative rates.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l06_acer3_n9_dh import branch, n9, phyto


parts: tuple[Component, ...] = (
    branch.Phytoceramidase(enzyme=n9.er.active, substrate=phyto, sphingoid=branch.base,
                           acyl=n9.acid).named("er_c20_1_phyto_release"),
)
start: dict[Stock, Quantity] = {}
