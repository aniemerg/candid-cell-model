"""ATXN3 on the VCP hexamer, where two scarce things are spent at once.

R-HSA-5688834, "ATXN3 binds VCP", in Josephin domain DUBs. Both proteins
are in this cell and have never met. l09_vcp supplies unloaded VCP
hexamers before adaptor recruitment and runs the UFD1-NPL4 motor that
extracts and delivers clients to the proteasome; l09_svip takes hexamers
out of that pool by retaining them on membrane SVIP patches; and
l01_atxn3 keeps a lysosome-facing ATXN3 cohort that strips polyubiquitin
from Rheb and so changes mTORC1 recruitment. This adds the contact between
them.

The question in two parts. The free partner that becomes limiting is the
unloaded VCP hexamer, and it was already contested: SVIP retention is the
one existing consumer of that pool, so a second consumer makes the pool
genuinely shared, and the competing reaction that sees it is SVIP
retention directly. The hexamer is also the reserve l09_vcp describes as
feeding adaptor recruitment, so taking hexamers out of it is taking them
from the extraction machinery. But the limitation runs both ways, which is
what makes this worth coding: ATXN3 held on the hexamer is ATXN3 not
editing ubiquitinated Rheb in l01_atxn3, so the same binding lowers
deubiquitination at the lysosome and the surviving chains keep
polyubiquitinated Rheb associated with mTORC1. One contact, two
mechanisms, each the other's cost.

Evidence
- The event's reference, PMID 10915768, on the association of ataxin-3
  with VCP/p97. The content used is the reaction the event names, a
  reversible one-to-one contact; no rate is reported.
- l09_svip's SvipContact established how this cell writes a reversible
  one-per-hexamer contact on the unloaded VCP pool, borrowing the UFD1
  unit-input encounter and 2 T residence. The same class and the same
  scales are reused here, unchanged, so the two competitors for the
  hexamer are written on one footing and differ only in amount.
- l09_vcp owns the hexamer, its supply and the motor; l01_atxn3 owns the
  ATXN3 cohort, its supply and its loss. Neither is redeclared and no
  second pool of either protein is opened.

Measured, borrowed, assumed
- Measured: that ataxin-3 and VCP associate.
- Borrowed: the 1/(U T) encounter and 2 T residence of l09_svip and
  l12_tgfb1i1's InhibitorBinding, and with them the choice to resolve no
  N-domain site and to charge no ATP for a passive contact.
- Assumed: one ATXN3 per hexamer. VCP has six N domains and the
  literature does not fix an occupancy, so this follows the choice
  l09_svip already made and recorded, "Do not resolve individual N-domain
  occupancy".
- The compartment caveat, stated rather than hidden: l01_atxn3 labels its
  cohort lysosome-facing, because that is where its own reaction needs it,
  while the VCP contact is made in the cytosol and at the ER. Both pools
  sit in this cell's single cytosolic compartment, so one ATXN3 cohort
  serves both and the label is its owner's description of where it uses
  it, not a separate pool. Reusing it is the right call under the rule
  against opening a second pool for one protein, but it does mean the
  competition below assumes the two uses draw on the same molecules, which
  a cell with resolved membrane microdomains would not.
- Not inferred: any deubiquitinating activity of ATXN3 on VCP clients.
  That is a distinct, substantial function, with its own Reactome events,
  and writing it would need ubiquitinated client states that l09_vcp's
  lumped extraction does not resolve. The contact is modelled here; what
  the bound enzyme then does to the clients passing through is not, and
  that is an unknown rather than a zero.

Material
One ATXN3 and one hexamer go into each complex and both come back on
release; nothing is created or retired here and neither pool's supply or
loss is touched. No ATP is charged for the contact, as l09_svip charges
none for retention.

Changes made in other owners' files, one line each with the reason.
l09_vcp now shares the unloaded hexamer, which SVIP retention and this
contact both spend. l01_atxn3 now shares its cohort, which this contact
and its own retirement both draw on. Both policies sit with their stocks,
and no import of this module is added to either, so nothing points back.

Comparison, once execution returns: with the SVIP patch at zero, raise
ATXN3 and follow free hexamers, the complex, SVIP-retained VCP, extracted
clients and polyubiquitinated Rheb with mTORC1 recruitment. Then supply
the SVIP patch as well, so all three demands on the hexamer are live, and
check that the two retention routes divide it under the shared ceiling
rather than each taking what it wants.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_atxn3 import editor
from runs.contributions.l09_vcp import hexamer
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JosephinContact(InhibitorBinding):
    source = (
        "Reactome R-HSA-5688834 with its reference PMID 10915768 on the "
        "ataxin-3 and VCP association. A reversible one-to-one contact; no "
        "rate is reported, so reuse the scales l09_svip borrowed for the "
        "other consumer of this hexamer, 1/(U T) encounter at unit partner "
        "and 2 T residence, with no N-domain occupancy resolved and no ATP "
        "charged for a passive contact. The bound enzyme's action on VCP "
        "clients is not modelled here."
    )


# One new stock, the complex. Both partners, their supplies, their losses
# and their ceilings belong to l01_atxn3 and l09_vcp.
bound = cell.stock(cytosol, "atxn3_vcp", U)
parts: tuple[Component, ...] = (
    JosephinContact(inhibitor=editor, partner=hexamer,
                    bound=bound).named("l06b_atxn3_vcp_contact"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
