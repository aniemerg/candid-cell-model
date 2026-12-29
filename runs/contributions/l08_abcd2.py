"""MAR04803. PMC8201181 discusses ABCD homodimers and mouse
adipose evidence for preferential C22:1 n-9 handling by ABCD2.
Use optional human ABCD2 homodimers without obligate ABCD1
pairing. Follow net acyl-CoA delivery per GEM at one ATP per chain.
Hydrolysis and any reactivation are unresolved as in l08_abcd1.

Compare ELOVL1 C24:1 supply and CERS2 output at matched
cis-13-docosenoyl-CoA. Track the intact ester on both faces
then C20:1 cis-11 plus C2. The first turn retains the distal cis
bond. Assume the dilute saturated-chain rates until that bond
requires distinct processing. Account for one O2, NAD+ and
local CoA consumed, with peroxide and NADH returned.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_erucoyl import c22
from runs.contributions.l06_c26 import turn
from runs.contributions.l08_abcd1 import VeryLongImport, atp_c, adp_c, phosphate_c, peroxisome
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ErucoylImport(VeryLongImport):
    source = (
        "Borrow human ABCD1 basal ATP midpoint 0.279 U and illustrative "
        "1 U chain midpoint, 1/T maximal turnover per dimer. No measured "
        "human ABCD2 rate implied."
    )


active = cell.stock(peroxisome, "abcd2_dimer", U)
inner = cell.stock(peroxisome, "cis_13_docosenoyl_coa", U)
product = cell.stock(peroxisome, "cis_11_eicosenoyl_coa", U)
steps, intermediates = turn("22_cis13", inner, product)
parts: tuple[Component, ...] = (
    ErucoylImport(dimer=active, outer=c22, inner=inner, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=c22).named("erucoyl_coa_access"),
    *steps,
    synthesis(active, 0 * U / T, source="Optional peroxisomal ABCD2 dimer delivery."),
    degradation(active, 0.05 / T, source="Borrow ABCD3 20 T dimer residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, inner, product, *intermediates)}
