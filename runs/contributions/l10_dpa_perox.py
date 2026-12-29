"""MAR02411. Compare acetyl-CoA delivery to CRAT and peroxide
production at fixed DHA precursor with or without imported 24:5n-6.

Keep the distal cis bonds at 6,9,12,15,18 through ACOX1 and HSD17B4,
then 4,7,10,13,16 in the C22 product. PMID 1679347 supports ACAA1
for straight-chain cleavage. Assume the dilute C24:6 coefficients of
l10_dha, including 1/(U² T) thiolysis, and both processed and intact
HSD17B4 as for l06_c26. One local CoA, one O2 and one NAD+ per turn
produce two thioesters from one, peroxide and NADH. No direct supply
of mitochondrial DPA or conversion of hepatocyte hours to model T.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l06_c26 import turn
from runs.nuclear_inventory import cell


c24 = cell.stock(peroxisome, "tetracosapentaenoyl_n6_coa", U)
dpa = cell.stock(peroxisome, "docosapentaenoyl_n6_coa", U)
parts: tuple[Component, ...]
parts, intermediates = turn("24_5_n6", c24, dpa)
start: dict[Stock, Quantity] = {s: 0 * U for s in (c24, dpa, *intermediates)}
