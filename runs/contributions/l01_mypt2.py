"""MYPT2 makes cardiac MYL2 Ser15 marking reversible.

OPM-O75116-O60237. Cell Signal PII S0898656805003050 supports
cardiac PP1delta targeting and Rho kinase inhibition through Thr646.
Transfer activity to ROCK2 without assigning the basal cardiac kinase.
Use optional MYPT2 sets with the small cardiac partner available and
select the same PP1delta reporter as MYPT1. Only active complexes
remove the shared MYLK3/MYLK4 mark. No extra heads or calcium sites.

At fixed kinase inputs compare incremental motor ATP use as MYPT2
competes for PP1. Both complex states hold one PP1 and one MYPT2.
Count a phosphate on inhibited complex and one on each marked MYL2.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_mbs85 import MBS85Block
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l02_mypt1 import MyosinTargeting
from runs.contributions.l09_pp1 import released
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_mylk3 import marked, unmarked
from runs.contributions.l12_rock2 import kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VentricularTargeting(MyosinTargeting):
    source = (
        "Borrow MYPT1 1 T assembly at unit input and 2 T residence. "
        "Use a common dilute PP1 catalytic rate of 1/(U T). Compare "
        "0.1 U assembled with 1 U MYLK3 at unit ATP for similar hazards."
    )


class VentricularBlock(MBS85Block):
    source = (
        "Borrow MBS85 inhibition, sharing and recovery assumptions "
        "for the homologous MYPT2 Thr646 site, including a 4 T "
        "recovery time and complete inhibition as the limiting case."
    )


free, active, inhibited = (
    cell.stock(cytosol, name, U) for name in ("mypt2_sets", "mypt2_pp1", "mypt2_pthr646_pp1")
)
parts: tuple[Component, ...] = (
    VentricularTargeting(regulator=free, catalytic=released, active=active,
                         modified=marked, plain=unmarked, pi=phosphate_c),
    VentricularBlock(rock=kinase, rho=signal, regulator=free, active=active, inhibited=inhibited,
                     atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U, inhibited: 0 * U}
