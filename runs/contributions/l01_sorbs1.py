"""APS-dependent insulin recruitment partitions c-Cbl from EGFR.

Q9BX66, PMID 15031295 reports APS dependence for CAP and c-Cbl
recruitment and insulin-responsive Cbl phosphorylation. Use a pulse
of recruitment-competent APS (SH2B2) with priming already supplied.
Select only CAP-associated Cbl. Assume brief receptor encounters
without depletion and exclude the recruited fraction from alternate
clients during the pulse. No claim that CAP is required for every
Cbl phosphorylation or that phospho-Cbl loses E3 activity.

At matched active insulin receptor vary APS and compare EGFR tagging.
The binary state retains one CAP and c-Cbl. The product adds APS and
one ATP phosphate. Keep it together until later sorting. Hepatocyte
SORBS1 half-lives of 53.093 and 52.265 h (PMID 29449567) cannot
determine turnover in this short adipocyte pulse or convert to T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_insr import active as receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_spry2 import active as cbl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CapCapture(TransContact):
    source = "Assume 1/(U T) binary encounter and 2 T mean residence."


class InsulinTransfer(Component):
    source = (
        "Lump APS docking and receptor transfer, assuming 1 T processing "
        "at unit partners in the dilute, low enzyme occupancy regime."
    )
    kinase: Stock = reads_amount(U)
    aps: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * aps * pair * atp,
                 per_cycle=[move(1, pair, marked), spend(1, aps), move(1, atp, adp)], publish_extent=True)


cap, aps, pair, marked = (cell.stock(cytosol, label, U) for label in (
    "available_sorbs1", "competent_sh2b2", "sorbs1_cbl", "sh2b2_sorbs1_pcbl",
))
parts: tuple[Component, ...] = (
    CapCapture(receptor=cap, sites=cbl, occupied=pair),
    Access(pool=pair).named("sorbs1_cbl_access"),
    InsulinTransfer(kinase=receptor, aps=aps, pair=pair, marked=marked, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cap, aps, pair, marked)}
