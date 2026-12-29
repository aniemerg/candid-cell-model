"""Q13009 TIAM1 and P18827 syndecan-1. Vary surface syndecan-1 at
matched TIAM1 and GDP-Rac1 and compare Rac1 loading and PAK3
activation with the lipid routes of l01_tiam1, which draw on the
same free TIAM1.

PMID 20361982 (Shepherd 2010, J Mol Biol 398:730; crystal structure,
binding measurements and cultured cells): the TIAM1 PDZ domain binds
the carboxy-terminal tail of syndecan-1, and cells need that coupling
for syndecan-1-dependent cell-matrix adhesion and the Rac1 activation
that goes with it. Demonstrated: the tail contact and its need for
adhesion-linked Rac1 activity. Assumed: every number below, and that
a tail-held TIAM1 exchanges on Rac1 the way a PIP2-held one does.
The other two record entries (PMID 15899863, IRSp53, and PMID
20332120, CCM1) concern other partners and are not used.

Limited case: syndecan-1 is read and not taken up. A TIAM1 on the
cytoplasmic tail should not withdraw the receptor from its matrix
contacts in l02_sdc1 and l06_sdc1_fn1, and the surface pool cannot
record tail occupancy apart from ectodomain occupancy. The fixed
tail count therefore absorbs occupancy by TIAM1 and by the other PDZ
partners of the tail (syntenin in l12_sdc1_mvb). It holds while
tail-held TIAM1 is small against surface syndecan-1 and overstates
recruitment beyond that. No new protein stock other than the held
state. Rac1 keeps its GTP until the existing l12_kalrn hydrolysis.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_tiam1 import free
from runs.contributions.l02_sdc1 import surface
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_armus import rac
from runs.contributions.l12_kalrn import inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailRecruitment(Component):
    source = (
        "PMID 20361982 gives the contact, no cellular rate. Borrow "
        "l01_tiam1: 1/(U T) capture at unit syndecan-1 and 2 T "
        "residence, and for exchange its PIP2 value, 0.5/(U U T), "
        "half the PIP3 rate. One GTP replaces one GDP per event "
        "and the held TIAM1 is kept. Held TIAM1 is protected from "
        "turnover, as the lipid-held forms are."
    )
    free: Stock = reads_amount(U)
    tails: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    dock = flow(source=free, target=held, rate=bind * free * tails)
    leave = flow(source=held, target=free, rate=off * held)
    load = cycle(rate=activity * held * resting * donor,
                 per_cycle=[move(1, resting, active), move(1, donor, released)],
                 publish_extent=True)


# Owned here: tail-held TIAM1. Free TIAM1 and GDP-Rac1 keep their
# owners and their one policy each (the access and allocation shares
# of TiamRecruitment in l01_tiam1). Surface syndecan-1 is read only.
# The held state has one route out and carries no policy.
held = cell.stock(cytosol, "sdc1_tail_tiam1", U)
parts: tuple[Component, ...] = (
    TailRecruitment(free=free, tails=surface, held=held, resting=inactive, active=rac,
                    donor=gtp, released=gdp).named("l01_sdc1_tail_tiam1"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
