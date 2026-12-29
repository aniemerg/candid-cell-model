"""PMID 9748228. BMP7 recruits ALK2 through activin type II
receptors in P19 cells. Transfer that choice to a compatible
human surface ACVR2A cohort. Use mature extracellular BMP7 dimer,
excluding matrix-bound prodomain complexes. Assume a matched pair
of type II receptors and two type I chains per assembled unit.
Keep this receptor cohort separate from generic KCP-responsive
ensembles and occupied BMP9:ACVR2A.

At fixed total BMP7 and ALK2 vary free ACVR2A pairs. Compare KCP
occupancy and SMAD5 phosphorylation. Each occupied state holds one
dimer and two ACVR2A chains. The full assembly additionally holds
two ALK2. Count one effective activation phosphate per ALK2 and
reuse the existing SMAD reactions after release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_kcp import ligand
from runs.contributions.l06_acvr1c import two as free
from runs.contributions.l03_acvr2a import alk2, activated, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BmpSevenRecruitment(Component):
    source = (
        "Assume concerted recruitment with unit encounter and 2 T "
        "escape. Use 1 T completion at unit ATP as in l03_acvr2a. "
        "Treat type I release after marking as rapid."
    )
    occupied: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U*T), nonnegative=True)
    recruit = cycle(rate=capture * occupied * kinase * kinase,
                    per_cycle=[move(1, occupied, full), spend(2, kinase)])
    abort = cycle(rate=off * full, per_cycle=[move(1, full, occupied), form(2, kinase)])
    mark = cycle(rate=activity * full * atp,
                 per_cycle=[move(1, full, occupied), form(2, active), move(2, atp, adp)],
                 publish_extent=True)


occupied, full = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_bmp7_acvr2a", "surface_bmp7_acvr2a_alk2",
))
parts: tuple[Component, ...] = (
    SkaPairing(first=free, second=ligand, pair=occupied).named("bmp7_acvr2a_capture"),
    BmpSevenRecruitment(occupied=occupied, kinase=alk2, full=full, active=activated, atp=atp_c, adp=adp_c),
    *(Access(pool=s).named("bmp7_acvr2a_" + name) for s, name in (
        (occupied, "choice"), (full, "resolution"),
    )),
    synthesis(free, 0 * U/T, source="Optional surface ACVR2A pair input."),
    degradation(free, 0.1/T, source="Borrow 10 T BMP9 receptor residence for free pairs."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
