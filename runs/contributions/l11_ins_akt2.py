"""Follow insulin through INSR, IRS1 and shared PI3K lipid to AS160.
Compare Rab10 and C2CD5-dependent GLUT4 delivery with a resting AKT2
pulse at fixed other PI3K inputs. Count both marks in active, CLIP3-bound
and AS160-engaged AKT2, one in primed, lost with retiring protein.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_ins_eif4b import mtorc2, pdpk
from runs.contributions.l06_tek import pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_c2cd5 import akt2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AktTwoActivation(Component):
    source = (
        "OPM-P01308-O60343. Insulin acts upstream of AKT. PMID 23344726 "
        "human muscle insulin response at Thr309 and Ser474, AS160 "
        "response can differ. In adipocytes choose the doubly marked "
        "AKT2 route, borrowing mTORC2 then PDPK1 order from AKT1 "
        "(PMID 15718470). Assume l05_ins_eif4b 0.5 U PIP3 recruitment "
        "midpoint without lipid use and unit kinase turnover at 1 U ATP "
        "and substrate. Omit partial activity and reversal during pulse. "
        "l11_akt2_as160 already owns the six-mark substrate reaction."
    )
    lipid: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    _local = lipid / (0.5 * U + lipid)
    ser474 = cycle(rate=transfer * first * resting * _local * atp,
                   per_cycle=[move(1, resting, primed), move(1, atp, adp)], publish_extent=True)
    thr309 = cycle(rate=transfer * second * primed * _local * atp,
                   per_cycle=[move(1, primed, active), move(1, atp, adp)], publish_extent=True)


resting = cell.stock(cytosol, "resting_akt2", U)
primed = cell.stock(cytosol, "akt2_ps474", U)
parts: tuple[Component, ...] = (
    AktTwoActivation(lipid=pip3, first=mtorc2, second=pdpk, resting=resting, primed=primed,
                     active=akt2, atp=atp_c, adp=adp_c),
    synthesis(resting, 0 * U / T, source="Optional AKT2 input enters unmarked."),
    *(part for label, pool in (("resting", resting), ("primed", primed)) for part in (
        Access(pool=pool).named("akt2_" + label + "_access"),
        degradation(pool, 0.1 / T, source="Match existing active AKT2 10 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {resting: 0 * U, primed: 0 * U}
