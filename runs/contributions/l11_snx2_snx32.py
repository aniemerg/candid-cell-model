"""SNX32 pairs with SNX2 as a third ESCPE-1 unit on the same return route.

CPX-8840 (Complex Portal, human, ECO:0000353) is one SNX2 (O60749) with one
SNX32 (Q86XE0). Its references PMID 37158588, 37089068, 38033809 and
37322239 come from the packet and are read as data. The cell's own basis
for this family is already in place: PMID 19619496 (Wassmer et al., Dev Cell
2009 17:110-122) for the membrane-bound retromer subcomplex as one SNX1 or
SNX2 with one SNX5 or SNX6, with that partner binding p150glued for dynein
transport, and PMID 17101778 (Rojas et al., Mol Cell Biol 2007) for SNX1
and SNX2 being interchangeable in receptor retrieval. SNX32 is the third
member of the SNX5/SNX6 side, which is what this complex adds.

What is new, and what is reused. Both subunits are already declared:
endosomal_free_snx2 in l01b_snx2_snx6 and free_snx32 in l11_snx32. Neither
was paired with the other. The unit built here packages the same held cargo
and uses the same dynein, dynactin, track and ATP as the SNX1:SNX6 unit of
l12_dctn1 and the SNX2:SNX6 unit of l01b_snx2_snx6, by reusing their
heterodimer and return components unchanged.

The consequence for the available subunits. Two pools are now contested in
two directions. SNX2 is shared with the SNX2:SNX6 pairing of l01b_snx2_snx6,
so at fixed SNX2 a SNX32 pulse moves units from one variant to the other,
and both pairings get the one allocation policy on that pool with this
change. SNX32 is shared with the SNX4:SNX32 sorter of l11_snx32, where it
selects apo-TFRC for EHD4-driven delivery, so SNX32 spent on an ESCPE-1
unit is SNX32 not available for that route, and the reverse. That two-way
competition is the point of this variant, and it needs no new subunit.

The consequence for cargo motion and force. The finished unit packages
cargo into a carrier and loads one dynein with dynactin for a trip along
the same track, spending one ATP, so the three variants compete for motors
and track as well as for subunits, and the Golgi return they feed is the
sum of all three. Nothing new is claimed about force: the rates are the
SNX1:SNX6 rates, so a unit built on SNX32 moves cargo exactly as the others
do, and only the supply differs.

Conditional and silent by default. free_snx32 and endosomal_free_snx2 both
rest at 0 U as pulse-only pools in their owners' files, so the default cell
is unchanged until both are supplied.

Suggested comparison, not run here: at fixed SNX2 and SNX6, raise SNX32 and
follow SNX2:SNX6 units, SNX2:SNX32 units, SNX4:SNX32 TFRC selection and
total Golgi return.

Counts. Each unit, carrier and traveling state holds one SNX2 and one
SNX32; add both carrier states to the cargo and VPS26B totals, and only
traveling holds dynein and dynactin, as l01b_snx2_snx6 counts them.

Values. Measured: the 1:1 composition and physical interaction evidence of
CPX-8840, and hepatocyte SNX2 at 1.88e+05 copies/cell (PMID 35579278 EV2
Tab3 row 2489), a whole-cell value that sets no local amount. The packet
gives no SNX32 copy number or half-life where it gives both for its
paralogues, which is consistent with a restricted expression pattern and is
one reason the cohort stays optional rather than resting at a unit amount.
Borrowed: 1/(U T) association and 2 T dwell from the ESCPE-1 heterodimer of
l01_snx6, and the whole return law of l12_dctn1, 1 T packaging at unit
inputs, 2 T carrier residence, unit motor loading and one ATP per trip at
the 1 U track midpoint. Assumed: SNX2:SNX32 behaves like SNX1:SNX6 and
SNX2:SNX6 in every rate, which is the main replaceable approximation, since
no affinity or rate was found for any of the three; the SNX1:SNX32 variant,
the SNX2 homodimer and the SNX2:SNX5 variant are left out, as l01b_snx2_snx6
leaves out its own; BACE1 diversion (l01b_bace1_snx6) and the WASH bridge
(l11_dnajc13) stay on SNX1:SNX6 units only, again following that module.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l12_dctn1 as route
from runs.contributions.l01_snx6 import EndosomalHeterodimer
from runs.contributions.l01b_snx2_snx6 import two
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_snx32 import free as snx32
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Snx32Return(route.EndosomeReturn):
    source = (
        "CPX-8840 with PMIDs 19619496 and 17101778. Rates assumed equal to "
        "the SNX1:SNX6 and SNX2:SNX6 routes: 1 T packaging at unit inputs, "
        "2 T carrier residence, unit motor loading and one ATP per trip at "
        "the 1 U track midpoint. No rate was found for any ESCPE-1 variant."
    )


unit, carrier, traveling = states = tuple(cell.stock(cytosol, label, U) for label in (
    "endosomal_snx2_snx32_units", "snx2_snx32_vps26b_cargo",
    "snx2_snx32_vps26b_dynein_dynactin",
))
parts: tuple[Component, ...] = (
    # Unit breakup and cargo packaging both draw on the assembled unit.
    Access(pool=unit).named("l11_snx2_snx32_unit_access"),
    EndosomalHeterodimer(receptor=two, sites=snx32, occupied=unit).named("l11_snx2_snx32_pair"),
    Snx32Return(selected=route.held, nexin=unit, carrier=carrier, motor=route.dynein,
                scaffold=route.dynactin, traveling=traveling, lattice=route.polymer,
                coat=route.free, ready=route.mobile, atp=route.atp_c, adp=route.adp_c,
                pi=route.phosphate_c).named("l11_snx2_snx32_return"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
