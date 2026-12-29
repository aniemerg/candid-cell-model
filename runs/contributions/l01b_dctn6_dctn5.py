"""O00399 and Q9BTE1. Resolve p27 and p25 out of the lumped pointed-end
remainder, so each can limit the dynactin complement on its own.

l12_dctn2 charges one matched "Arp1 and all capping and pointed-end
partners" set per dynactin and l01_actr10 has already taken ACTR10 and
DCTN4 out of it, leaving arp1_barbed_cap_p27_p25_sets: eight Arp1, the
barbed-end capping heterodimer and one p27/p25 pair. Supply that set
without its p27 and p25 and add the two subunits separately, so the
existing chain from remainder through the complement to free dynactin,
BICD2 recruitment and retrograde delivery is unchanged while either
subunit's supply can now hold it up. Both lumped pulses still work and
add to this, as in l01b_wdpcp_intu.

Shared membership, not a declared dimer: PMID 25809162 (Urnavicius et
al. 2015, cryo-EM of mammalian dynactin) places one copy each of Arp11,
p62, p25 and p27 at the pointed end of the Arp1 filament, and
PMID 22918948 (Yeh et al. 2012, human cells) reports that Arp11 and p62
depletion destabilizes the complex while p27 and p25 are peripheral and
their loss leaves it intact, so the pointed-end module is a
cargo-targeting rather than a structural element. Whether p25 and p27
touch each other is not resolved here, so neither a soluble p25:p27
dimer nor a binding order is asserted: each joins the shared set.

Measured context, from the hepatocyte totals this queue supplies (Niu
et al., PMID 35579278, EV2 Tab3, median of three primary human
hepatocyte estimates): DCTN6 119966 copies per cell (row 2016, from
147747, 74691 and 119966), against ACTR10 37315 (row 9639), DCTN4 89940
(row 9965) and ACTR1A 361504 (row 4834). At eight Arp1 per filament the
ACTR1A total is about 45000 filament equivalents, close to the ACTR10
total, while DCTN6 is roughly threefold higher. So in that tissue p27
is in excess and Arp11 is the scarcest pointed-end subunit: the answer
to whether p27 supply limits the complex is no, there, and the
threefold excess is consistent with a share of p27 sitting outside
dynactin as PMID 22918948 reports. Totals include incorporated material
and say nothing about the free fraction, ploidy or U, so they do not
initialize these pools; DCTN5 has no estimate in either table, which is
unknown rather than zero. Implemented here, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_actr10 import remainder
from runs.contributions.l01_bbs5 import BbsAddition
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PointedEndSubunit(BbsAddition):
    source = (
        "Borrow the irreversible 1/(U T) addition at unit partners that "
        "l01_bbs5 uses for coat subunits and l01_actr10 for the pointed "
        "end itself. Assumed: stable incorporation over the pulse, one "
        "copy of each subunit per set as PMID 25809162 resolves, and an "
        "order chosen for bookkeeping only. The order decides which "
        "subunit's shortage leaves a half-finished set, not which "
        "shortage holds up the complement: either one stops it."
    )


# The set without its p27 and p25: eight Arp1 and the barbed-end cap.
base, p25, p27, partial = states = tuple(cell.stock(cytosol, name, U) for name in (
    "arp1_barbed_cap_sets", "available_dctn5", "available_dctn6", "arp1_barbed_cap_p25_sets",
))
parts: tuple[Component, ...] = (
    PointedEndSubunit(precursor=base, incoming=p25, product=partial).named("l01b_dctn5_addition"),
    PointedEndSubunit(precursor=partial, incoming=p27, product=remainder).named("l01b_dctn6_addition"),
)
# Compare completed pointed ends, free dynactin and BICD2 delivery with
# p25 or p27 withheld at a fixed Arp1 and cap pulse, and with p27 at the
# threefold excess the hepatocyte totals suggest. Each partial set holds
# one p25, and each completed set one of each, so both subunits stay in
# their own balance through the complement and every dynactin built from
# it. No turnover owner for either free subunit yet, as for ACTR10 and
# DCTN4: neither has a half-life in the hepatocyte table.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
