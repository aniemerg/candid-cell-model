"""At matched eIF5 and CDH1 template vary active BZW1 and compare
48S residence and subsequent CDH1 delivery. Count a retained scanner
in 40S and eIF2-GTP totals. No 60S or phosphate is spent on capture.
Keep the separate BZW2 pre-loading route unchanged.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l05_cdh1_translation import scanning
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MimicDelay(SkaPairing):
    source = (
        "Q7L1Q6 PMIDs 29470543 and 34260931 reporter evidence for "
        "5MP2 antagonism of eIF5. Test temporary eIF2 contact on a "
        "scanner excluding eIF5 until release. CDH1 is a shared tracer, "
        "not a demonstrated selective target. Borrow BZW2 association "
        "1/(U T) and 0.5/T escape. No sequence-specific effect inferred. "
        "Ignore turnover over this pulse without mapping liver hours."
    )


free = cell.stock(cytosol, "available_bzw1", U)
held = cell.stock(cytosol, "bzw1_cdh1_48s_eif2_gtp", U)
parts: tuple[Component, ...] = (
    Access(pool=scanning).named("cdh1_scanning_access"),
    MimicDelay(first=free, second=scanning, pair=held),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
