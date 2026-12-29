"""SEC22B is COPII cargo in its own right: SEC24A/B with SEC23A pick up
the closed R-SNARE in the ER and deliver the pool the Q set pairs with.

R-HSA-5694319 (Reactome human release 99, in R-HSA-5694530 Cargo
concentration in the ER) is the ER-membrane assembly SEC24A,B:SEC23A:
SEC22B O75396, with SEC24A O95486, SEC24B O95487 and SEC23A Q15436. The
cell has both ends and not the middle. l11_bet1 holds `available_sec22b`
as the free R-SNARE that pairs with the early Q set to make the complete
four-helix bundle, and l11_sec24d sorts that preassembled Q set into COPII
with SEC24D, SAR1A-GTP and a coat slot -- but its own note says it
excludes SEC22B until uncoating, so the R-SNARE's own packaging was never
modelled and its free pool had no source.

How the assembly changes local cargo transfer. PMID 17499046 (Mancias and
Goldberg, Mol Cell 2007;26:403-14) is specific about what the coat
recognises: the transport signal on Sec22 for packaging into COPII-coated
vesicles is a conformational epitope, formed when the longin domain folds
back against the SNARE motif in the closed state, rather than a linear
sorting motif. So the cargo is the closed, unpaired SNARE, and SEC22B
already in a SNARE complex is not a substrate. That is why this route
draws on a separate ER-resident closed pool and delivers into
`available_sec22b` rather than taking SEC22B from the assembled bundle,
and it is the one point where this implementation is shaped by the
evidence rather than by the generic export pattern.

Free and assembled participants, at the right membrane. The coat side is
deliberately not re-resolved. SEC23A is the inner-coat partner of SEC24
and this cell already carries the SEC23:SEC24 inner coat as the single
`copii_available_capacity` unit of l11_copii that every export route buds
against and returns -- l11_sec24d says as much, treating SEC23 as
permissive -- so adding a separate SEC23A pool here would count the same
protein twice. What is resolved is the paralog that does the selecting:
a free SEC24A/B pool at the ER membrane, consumed into the coated carrier
and returned on uncoating, alongside one SAR1A-GTP that is returned as
SAR1A-GDP with one phosphate. Each loaded carrier therefore holds one
SEC22B, one SEC24A/B, one coat slot and one SAR1A; the delivered SEC22B
holds none of them.

What another component sees. The SEC22B this route delivers is the pool
l11_bet1 pairs with the assembled STX5:GOSR2:BET1 Q set, so packaging
rate sets how much complete early-secretory SNARE complex can form, and
through that the ER-to-Golgi fusion the Q-set route feeds. The two sides
now compete properly: the Q set and the R-SNARE each consume a SEC24
paralog, a coat slot and a SAR1A-GTP, and the coat capacity carries the
allocation policy added to l11_copii earlier in this run, and SAR1A-GTP
keeps the single `sar1a_export_or_autophagy` policy that l11_sec23b
declares for it. Compare complete SNARE
sets and coat occupancy at matched ER cargo as SEC24A/B supply varies.

Quantities. Measured, recorded and deliberately not converted: the
primary human hepatocyte totals of PMID 35579278 EV2 Tab3 give SEC22B
2.59e+06 copies per cell (row 2594) against SEC24A 1.86e+05 (row 2854)
and SEC23A 5.8e+05 (row 5810). The roughly fourteenfold excess of the
cargo over the selecting paralog is the useful part -- it is what a
catalytic coat picking up an abundant cargo should look like, and it
argues the adaptor and not the cargo is limiting -- but these are
whole-cell, without ploidy correction, ER fraction, assembled fraction or
a copies-to-U mapping, so no amount is set from them. The half-lives
(PMID 29449567 Data 2: SEC22B 93.704 and 77.282 h row 4261, SEC24B 75.722
and 77.261 h row 4266, SEC23A 116.429 and 128.658 h row 4262) are
gene-level, in hours with no mapping to T, and do not separate free from
assembled protein; SEC22B's loss is not touched here, since its pool
belongs to l11_bet1. Borrowed: the whole QSetSorting mechanism of
l11_sec24d unchanged -- 0.9/T capture at unit reactants and 1.6/T
GAP-assisted uncoating with the adaptor, coat and SAR1A-GDP returned
together -- so the R-SNARE and the Q set are packaged on identical terms
and neither is given a preference the evidence does not support; and the
0.2/T orphan loss this cell uses for unpaired subunits. Assumed: that
SEC24A and SEC24B are interchangeable here and counted as one pool, which
is what the complex's own "SEC24A,B" naming implies and which no rate
distinguishes; and that the closed conformation is a fixed property of the
ER-resident pool rather than an equilibrium, so no opening or closing
reaction is written. That last one is the main replaceable approximation:
PMID 17499046 makes the epitope conformational, so a model with an
open-closed equilibrium would make packaging compete with SNARE pairing
for the same molecules. Implemented without execution on an illustrative
U,T scale; silent until the ER cargo and the adaptor are supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_bet1 import sec22b
from runs.contributions.l11_copii import free as coat
from runs.contributions.l11_sar1a import active, resting
from runs.contributions.l11_sec24d import QSetSorting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Sec22bPackaging(QSetSorting):
    source = (
        "R-HSA-5694319 with PMID 17499046: the transport signal on "
        "Sec22 for packaging into COPII-coated vesicles is a "
        "conformational epitope of the closed SNARE, not a linear "
        "motif, so the cargo here is the closed ER-resident form and "
        "not SEC22B held in a SNARE complex. Reuse the l11_sec24d "
        "sorting mechanism and rates unchanged, with SEC24A and SEC24B "
        "pooled as the one selecting paralog the complex names and "
        "SEC23A left inside the shared inner-coat slot rather than "
        "counted again. One cargo, one adaptor, one coat slot and one "
        "SAR1A-GTP per carrier; the adaptor, slot and SAR1A-GDP come "
        "back on uncoating with one phosphate, and water is buffered. "
        "No rate for Sec22 packaging is reported."
    )


# Each loaded carrier holds one closed SEC22B, one SEC24A/B, one coat slot and
# one SAR1A; the delivered R-SNARE holds none of them and joins the free pool
# l11_bet1 owns.
cargo, adaptor, loaded = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_closed_sec22b", "available_sec24a_sec24b", "copii_sec24ab_sar1a_sec22b",
    )
)
parts: tuple[Component, ...] = (
    # Packaging competes with loss on the ER cargo and on the free adaptor.
    Access(pool=cargo).named("l11b_er_closed_sec22b_access"),
    Access(pool=adaptor).named("l11b_sec24ab_access"),
    Sec22bPackaging(adaptor=adaptor, coat=coat, active=active, resting=resting, er=cargo,
                    loaded=loaded, accessible=sec22b,
                    pi=phosphate_c).named("l11b_sec22b_copii_packaging"),
    synthesis(cargo, 0 * U / T, source=(
        "Optional ER-resident closed SEC22B. Zero by default: no translation "
        "of it exists to reuse, and the hepatocyte total of 2.59e+06 copies "
        "per cell carries no ER or closed fraction. l11_bet1 starts its free "
        "pool at 1 U, which is the preassembled background this route "
        "resolves.")),
    degradation(cargo, 0.2 / T, source=(
        "Assume a 5 T lifetime for cargo that never leaves the ER, the orphan "
        "convention this cell uses. The hepatocyte SEC22B half-lives of "
        "93.704 and 77.282 h are gene-level and not mapped to T, and the free "
        "pool's loss belongs to l11_bet1, so this covers only the ER form.")),
    synthesis(adaptor, 0 * U / T, source=(
        "Optional SEC24A/B cohort. Zero by default; the hepatocyte SEC24A "
        "total of 1.86e+05 copies is whole-cell with no ER or free fraction.")),
    degradation(adaptor, 0.2 / T, source=(
        "Assume a 5 T lifetime for the free adaptor, matching the other free "
        "coat subunit pools here. The adaptor is returned by uncoating, so "
        "this retires only what is not in a carrier.")),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
