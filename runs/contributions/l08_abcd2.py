"""MAR04803. PMC8201181 discusses ABCD homodimers and mouse
adipose evidence for preferential C22:1 n-9 handling by ABCD2.
Use optional human ABCD2 homodimers without obligate ABCD1
pairing. Follow net acyl-CoA delivery per GEM at one ATP per chain.
Hydrolysis and any reactivation are unresolved as in l08_abcd1.

MAR04811. PMID 21145416 human ABCD2 complementation
supports C22:0 oxidation. Assign equal binding weights for C22:0
and C22:1 at shared dimers. Compare CERS2 saturated lipid supply
as docosanoyl-CoA goes to peroxisomal C22 processing instead of
ER ELOVL1. Each net C22:0 delivery retains its CoA and diverts one
ATP from the common supply.

MAR06597. PMID 21209459 links ABCD2 abundance inversely to
phospholipid C24:1 in cells, indirect support only. Assume this
includes cis-15 C24:1 and extend equal competition to that ester.
Compare ER C26:1 production and local acetyl supply at matched
nervonoyl input. Two turns yield C20:1 plus two acetyl groups
while preserving n-9 geometry and consuming two local free CoA.

Compare ELOVL1 C24:1 supply and CERS2 output at matched
cis-13-docosenoyl-CoA. Track the intact ester on both faces
then C20:1 cis-11 plus C2. The first turn retains the distal cis
bond. Assume the dilute saturated-chain rates until that bond
requires distinct processing. Account for one O2, NAD+ and
local CoA consumed, with peroxide and NADH returned.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, reads_amount
from runs.contributions.l05_nervonoyl import c24
from runs.contributions.l05_elovl1 import c22 as saturated
from runs.contributions.l06_c24_to_c14 import chains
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

    donor: Stock = reads_amount(U)
    recipient: Stock = reads_amount(U)
    long_chain: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    _capacity = VeryLongImport.turnover * VeryLongImport.dimer / (
        VeryLongImport.half + VeryLongImport.outer + donor + long_chain
    ) * VeryLongImport.atp / (VeryLongImport.km + VeryLongImport.atp)
    capture = cycle(
        rate=_capacity * VeryLongImport.outer,
        per_cycle=[move(1, VeryLongImport.outer, VeryLongImport.inner),
                   move(1, VeryLongImport.atp, VeryLongImport.adp), form(1, VeryLongImport.pi)],
        publish_extent=True,
    )
    take_nervonoyl = cycle(
        rate=_capacity * long_chain,
        per_cycle=[move(1, long_chain, delivered), move(1, VeryLongImport.atp, VeryLongImport.adp),
                   form(1, VeryLongImport.pi)], publish_extent=True,
    )
    take_saturated = cycle(
        rate=_capacity * donor,
        per_cycle=[move(1, donor, recipient), move(1, VeryLongImport.atp, VeryLongImport.adp),
                   form(1, VeryLongImport.pi)], publish_extent=True,
    )


active = cell.stock(peroxisome, "abcd2_dimer", U)
inner = cell.stock(peroxisome, "cis_13_docosenoyl_coa", U)
product = cell.stock(peroxisome, "cis_11_eicosenoyl_coa", U)
nervonoyl = cell.stock(peroxisome, "cis_15_tetracosenoyl_coa", U)
first, c24_steps = turn("24_cis15", nervonoyl, inner)
steps, intermediates = turn("22_cis13", inner, product)
parts: tuple[Component, ...] = (
    ErucoylImport(dimer=active, outer=c22, inner=inner, atp=atp_c, adp=adp_c, pi=phosphate_c,
                  long_chain=c24, delivered=nervonoyl, donor=saturated, recipient=chains[22]),
    Access(pool=saturated).named("cytosolic_docosanoyl_access"),
    Access(pool=c22).named("erucoyl_coa_access"),
    *first, *steps,
    synthesis(active, 0 * U / T, source="Optional peroxisomal ABCD2 dimer delivery."),
    degradation(active, 0.05 / T, source="Borrow ABCD3 20 T dimer residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, inner, product, nervonoyl, *c24_steps, *intermediates)}
