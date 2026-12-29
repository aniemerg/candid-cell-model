"""Human-GEM 2.2.0 MAR03349 (CC BY 4.0), RHEA:47445.
Select ACAA1. Follow an already imported 9Z C18 ester to 7Z C16
and 5Z C14, preserving n-9 position and keeping the mitochondrial
route separate. At fixed oxygen vary ACAA1 and compare ketone
retention with CRAT supply. Two turns produce two C2 esters, two
NADH and two peroxide with no saturation of the original bond.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_c26 import px, turn
from runs.nuclear_inventory import cell


# The remaining cis bond is distal to the first two oxidation sites.
# Assume the same dilute ACOX1, HSD17B4 and ACAA1 turnover as for
# saturated chains. The enoyl intermediates here are 2E,9Z and 2E,7Z.
oleoyl = cell.stock(px.peroxisome, "oleoyl_coa", U)
c16 = cell.stock(px.peroxisome, "cis_7_hexadecenoyl_coa", U)
c14 = cell.stock(px.peroxisome, "cis_5_tetradecenoyl_coa", U)
first, i18 = turn("18_n9", oleoyl, c16)
second, i16 = turn("16_n9", c16, c14)
parts: tuple[Component, ...] = (*first, *second)
start: dict[Stock, Quantity] = {s: 0 * U for s in (oleoyl, c16, c14, *i18, *i16)}
