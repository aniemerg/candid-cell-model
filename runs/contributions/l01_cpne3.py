"""Calcium-dependent recruitment onto HER2 pY1248.

O75131. PMID 20010870 reports calcium-dependent membrane association
and recognition of phosphorylated HER2 Y1248. Use rapid, buffered
calcium and phospholipid occupancy. Assume occupied tails inaccessible
to PTPN18 while their kinase remains active in trans. No separate
protein kinase activity assigned to copine.

Vary calcium at matched CPNE3 and compare PTPN18 phosphate release
and availability of unmodified HER2 for HER3. Bound carries one
receptor, phosphate and copine. Count both writing extents for total
ATP debit. Hepatocyte half-lives 75.419 and 72.993 h (PMID 29449567)
do not calibrate contact kinetics during the short receptor pulse.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, move, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_s100p import TailCapture
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ptpn18 import free, marked, exchange, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CopineDock(TailCapture):
    source = (
        "Use one CPNE3 equivalent on the calcium sensor port. Assume "
        "1 U calcium midpoint, 1/(U T) capture and 2 T residence."
    )


class DockedKinase(Component):
    source = "Retain original trans activity per occupied HER2 against other unmarked tails."
    kinase: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    write = cycle(rate=exchange.writing * kinase * bare * atp,
                  per_cycle=[move(1, bare, product), move(1, atp, adp)], publish_extent=True)


copine = cell.stock(cytosol, "mobile_cpne3", U)
held = cell.stock(cytosol, "cpne3_her2_py1248", U)
parts: tuple[Component, ...] = (
    Access(pool=marked).named("her2_py1248_access"),
    # Mobile CPNE3 is now spent by this docking and by the calcium-dependent
    # binding to inner-leaflet PS of l10b_cpne3_ps, R-HSA-5333678, which
    # replaces the phospholipid occupancy assumed above with a pool that
    # exists. Two components draw on it, so it needs one sharing policy,
    # declared here with the stock. No import of that module is added here.
    Access(pool=copine).named("mobile_cpne3_access"),
    CopineDock(ca=calcium, dimer=copine, site=marked, bound=held),
    DockedKinase(kinase=held, bare=free, product=marked, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {copine: 0 * U, held: 0 * U}
