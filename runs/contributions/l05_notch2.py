"""R-HSA-1912367. Human 3' UTR reporter study PMID 19773441
supports miR-34a targeting of both receptors. Borrow direction only
for an optional responsive cohort. At matched NOTCH1 transcription
and limiting AGO2:miR-34a, add NOTCH2 mRNA. Compare NOTCH1 starts
and TNRC6C availability. Exclude miR-34b/c from the family input.
Count one message per bound unit, plus available, inactive and
cleared transcripts. Ribosomes finish independently. Pool ER targeting
into translation completion, retaining protein as an ER precursor.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr, l04_mir34 as family
from runs.contributions.l05_notch_mir200c import NotchCapture, effector
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NotchTwoTarget(NotchCapture):
    source = (
        "Borrow NOTCH1 1/T unit binding and release, 0.25/T "
        "message inactivation. TNRC6C as the representative effector."
    )


message, bound, inactive, engaged, precursor = (
    cell.stock(cytosol, "notch2_" + key, U)
    for key in ("mrna", "mir34a_ago2_tnrc6c", "inactive_mrna", "ribosomes", "er_precursor")
)
parts: tuple[Component, ...] = (
    Access(pool=message).named("notch2_template_access"),
    NotchTwoTarget(message=message, loaded=family.loaded, bound=bound,
                   effector=effector, inactive=inactive),
    tr.MessageDecay(message=message, inactive=inactive).named("notch2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("notch2_translation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, bound, inactive, engaged, precursor)}
