"""UPB-Q6PIF6-Q96GE6. One CALML4 light-chain pool serves two class
VII myosins, so its supply limits both.

PMID 32209652 (enterocytes, brush border, and binding assays):
CALML4 is a component of the intermicrovillar adhesion complex, a
direct binding partner of myosin-7b and its light chain; CALML4 tip
enrichment depends strictly on that association, and disrupting
CALML4 gives brush border defects like the loss of other IMAC
components. The same work shows CALML4 can also associate with the
Usher complex myosin, myosin-7a. PMIDs 24725409 and 26812017 are
the earlier IMAC papers already used by l12_cdhr2.

l12_calml4 has the MYO7B arm: a light chain loads the motor before
it carries CDHR2 cargo to the microvillar tip. Coded here is the
second association: one available CALML4 loads one available MYO7A
of l12_myo7a, reversibly. A loaded MYO7A is withdrawn from the free
motor pool that RPE melanosome capture, SANS anchoring in
l02_sans_myo7a, USH2 transit and SPTBN5 opsin carriage draw on, and
the CALML4 on it is not available to MYO7B. So raising either motor
lowers what the other complex can assemble from one light-chain
supply.

No activity is assigned to the MYO7A:CALML4 form. The strict light
chain requirement is measured for MYO7B only and is not transferred
here, so this arm is sequestration alone. No affinity was reported
for either contact. The hair-cell, retinal and intestinal pools are
kept as their owners defined them; this contact is the shared
cytosolic step before any of them. Both inputs are absent by default.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l12_calml4 import light
from runs.contributions.l12_myo7a import motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LightChainLoading(SkaPairing):
    source = (
        "PMID 32209652, direction only. Assume one CALML4 per MYO7A "
        "and the light-chain scales of l12_calml4: 1/(U T) encounter "
        "and the 2 T residence it assumes before cargo capture."
    )


loaded = cell.stock(cytosol, "myo7a_calml4", U)
parts: tuple[Component, ...] = (
    LightChainLoading(first=motor, second=light, pair=loaded).named("l02_myo7a_calml4_loading"),
)
# Loaded counts one MYO7A and one CALML4 until it comes apart.
start: dict[Stock, Quantity] = {loaded: 0 * U}
