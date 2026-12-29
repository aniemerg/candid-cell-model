"""O00634 netrin-3 and Q92859 neogenin. The step behind the reported
positive effect is receptor occupancy: netrin-3 binds neogenin at the
filopodial tip, the same receptor pool netrin-1 uses. What changes for
neogenin's partners is availability. A tip receptor carrying netrin-3
is not carrying netrin-1, so the RGMA co-contact and the trimer
cluster of l11_rgma fall, and the netrin-1 sites it leaves are free for
DCC and DSCAM. The receptor is also withheld from the HJV coreceptor
pairing of l01_neo1.

PMID 10366627 (Wang 1999; recombinant netrin-3 and receptor binding)
characterizes netrin-3 and its binding to the netrin receptor family,
with weaker binding than netrin-1; PMIDs 15520228 and 28245592 are
later reports in the record. Demonstrated: netrin-3 binding to this
receptor family. Assumed: 1:1 occupancy at the tip and the rates.

The rates are the NeoContact values unchanged, which is what that
class is for: it borrows the DCC capture and residence "to isolate
competition without affinity bias". The weaker netrin-3 binding the
record reports is therefore not represented, and this cohort compares
the two ligands at equal per-encounter terms. A later file with a
measured ratio should set netrin-3's release higher; doing it without
one would be inventing the number.

Netrin-3 is supplied from outside as its own site pool, like the
netrin-1 sites of l01_myo10, with no secretion route in this cell.
The hepatocyte total of 7.66e3 copies per cell in the entry is a
whole-cell protein count, not an available site amount, and is not
converted to U. Empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l12_neo1_motor import NeoContact, tip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ThirdNetrinContact(NeoContact):
    source = (
        "PMID 10366627 gives the binding, no affinity transferred. "
        "The l12_neo1_motor NeoContact rates unchanged, so netrin-1 "
        "and netrin-3 compete for tip neogenin on equal terms."
    )


# Owned here: the netrin-3 site pool and the occupied tip receptor.
# Tip neogenin keeps its owner, l12_neo1_motor; it gained a second
# consumer here, so its one policy was added there. The occupied state
# has one route out, release.
sites = cell.stock(cytosol, "opposing_ntn3_sites", U)
bound = cell.stock(cytosol, "filopodial_neo1_ntn3", U)
parts: tuple[Component, ...] = (
    ThirdNetrinContact(receptor=tip, sites=sites, occupied=bound).named("l01_neo1_ntn3"),
)
start: dict[Stock, Quantity] = {sites: 0 * U, bound: 0 * U}
