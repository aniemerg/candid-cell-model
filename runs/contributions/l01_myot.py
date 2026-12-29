"""Compare titin anchoring and thin-unit decoration in peripheral Z-discs.

Count ACTN2-bound MYOT with an open dimer and one PIP2. Actin-bound
MYOT holds one mature ACTC1-ADP footprint until release. Restrict to
initial encounters before higher-order crosslinking. No displacement
of existing decorated units or second skeletal actin pool.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_actc1 import mature
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_actn2 import opened
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MyotilinContact(SkaPairing):
    source = (
        "Q9UBF9 PMID 10958653 and doi:10.1371/journal.pbio.3001148 "
        "alpha-actinin binding and competition with tropomyosin for "
        "F-actin. Test alternative initial contacts for free myotilin. "
        "Assume open ACTN2 only and equal 1/(U T) capture and 0.5/T "
        "release as for ACTN2 opening. Omit myotilin dimerization."
    )


free, actin, actinin = states = tuple(cell.stock(cytosol, key, U) for key in
    ("free_myotilin", "myot_actc1_adp", "myot_actn2_pip2"))
parts: tuple[Component, ...] = (
    Access(pool=free).named("myotilin_access"),
    MyotilinContact(first=free, second=mature, pair=actin).named("myot_actc1"),
    MyotilinContact(first=free, second=opened, pair=actinin).named("myot_actn2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
