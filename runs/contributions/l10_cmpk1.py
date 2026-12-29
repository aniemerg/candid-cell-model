"""DCTPP1 feeds dCMP. At fixed ATP compare DCTD demand and RRM1
feedback across dATP inputs. Either adenylate can store a terminal
phosphate on dCDP, and the opposite acceptor can recover it. Count
dCMP plus dCDP and each adenylate family separately.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dctd import dcmp
from runs.contributions.l02_dolichol import ump
from runs.contributions.l02_glycan import udp
from runs.contributions.l02_rrm1 import datp
from runs.contributions.l05_txnrd1 import dadp
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uck1 import cmpk1
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DeoxycytidylateTransfer(Component):
    source = (
        "Human-GEM MAR08454. Human UMP/CMP kinase Cancer Res 62 "
        "(2002) 1624 Table 2 supports multiple donors. P30085 favors "
        "ribonucleotides. Assume equal ATP and dATP weight, tenfold "
        "lower dilute activity than CMP salvage and unit equilibrium "
        "ratios, buffered Mg. Reuse l09_uck1 enzyme and turnover. "
        "Hepatocyte total 571000 copies/cell PMID 35579278 lacks "
        "active fraction and copies/U."
    )
    sites: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    high: Stock = reads_amount(U)
    low: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    charge = cycle(
        rate=activity * sites * mono * high,
        per_cycle=[move(1, mono, di), move(1, high, low)], publish_extent=True,
    )
    recover = cycle(
        rate=activity * sites * di * low,
        per_cycle=[move(1, di, mono), move(1, low, high)], publish_extent=True,
    )


dcdp = cell.stock(cytosol, "dcdp", U)
parts: tuple[Component, ...] = (
    DeoxycytidylateTransfer(sites=cmpk1, mono=dcmp, di=dcdp, high=datp, low=dadp).named("cmpk1_datp"),
    DeoxycytidylateTransfer(sites=cmpk1, mono=dcmp, di=dcdp, high=atp_c, low=adp_c).named("cmpk1_atp"),
    # Four unit demands on cytosolic dCMP: the two transfers above,
    # DCTD deamination (l01_dctd) and NT5C1A hydrolysis (l05_nt5c1a).
    # The default ceiling covers two.
    Access(pool=dcmp, ceiling=4 / T).named("cytosolic_dcmp_access"),
    Access(pool=dcdp).named("cytosolic_dcdp_access"),
)
start: dict[Stock, Quantity] = {dcdp: 0 * U}


class RiboPyrimidineTransfer(Component):
    source = (
        "MAR07869. Human CMPK1 Cancer Res 62 (2002) 1624 Table 2 "
        "supports dATP use. Match the l09_uck1 dilute ribonucleotide "
        "coefficient and assume unit equilibrium ratio at buffered Mg. "
        "Only this dATP branch added. Existing ATP charging remains. "
        "At fixed UMP, extra dATP can deliver UDP to NDPK while reducing "
        "RRM1 feedback. Count ribopyrimidine and deoxyadenylate separately."
    )
    sites: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    high: Stock = reads_amount(U)
    low: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    charge = cycle(
        rate=activity * sites * mono * high,
        per_cycle=[move(1, mono, di), move(1, high, low)], publish_extent=True,
    )
    recover = cycle(
        rate=activity * sites * di * low,
        per_cycle=[move(1, di, mono), move(1, low, high)], publish_extent=True,
    )


uridyl = RiboPyrimidineTransfer(sites=cmpk1, mono=ump, di=udp, high=datp, low=dadp)
parts += (uridyl.named("cmpk1_ump_datp"),)
