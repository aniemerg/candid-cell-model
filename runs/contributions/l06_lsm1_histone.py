"""UPB-O15116-Q14493, PMID 18172165 and 36041871. Resolve an optional
end-of-S-phase branch on translated H2A. LSM1-7 recognizes the tail on
the SLBP-containing RNA, with no requirement for direct protein binding.
Compare ring occupancy and ALDH2 decapping with matched H2A pulses.
Count one SLBP until disposal, one ring in occupied, and five uridylates
in both tailed states. Return SLBP as in l04_h2a_slbp and leave the
message body in its inactive ledger. Basal silence remains separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_h2a_slbp as h
from runs.contributions.l02_dolichol import ump
from runs.contributions.l04_dcp2 import lsm
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tut7 import active, utp, ppi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HistoneTailDecay(Component):
    source = (
        "Assume a representative five-U tail added processively by TUT7, "
        "first addition limiting. Use H2A ribosome engagement as a proxy "
        "for recent translation with half response at 1 U. Buffer 3'hExo, "
        "UPF1 and terminal nucleases. Borrow 1 T unit-pool ring encounter "
        "and 1 T service from ALDH2. End-S context absent by default."
    )
    template: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    tailed: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    residue: Stock = reads_amount(U)
    end_s = parameter(0, within=(0, 1))
    activity = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    disposal = parameter(1 / T, nonnegative=True)
    tail = cycle(rate=end_s * activity * enzyme * template * donor * engaged / (1 * U + engaged),
                 per_cycle=[move(1, template, tailed), spend(5, donor), form(5, released)],
                 publish_extent=True)
    capture = cycle(rate=association * tailed * ring,
                    per_cycle=[move(1, tailed, occupied), spend(1, ring)])
    finish = cycle(rate=disposal * occupied,
                   per_cycle=[move(1, occupied, inactive), form(1, ring), form(1, factor),
                              form(5, residue)], publish_extent=True)


tailed = cell.stock(cytosol, "oligouridylated_slbp_h2a", U)
occupied = cell.stock(cytosol, "lsm1_7_oligouridylated_slbp_h2a", U)
parts: tuple[Component, ...] = (
    Access(pool=lsm).named("lsm1_ring_access"),
    HistoneTailDecay(template=h.template, engaged=h.engaged, enzyme=active, donor=utp,
                     released=ppi, tailed=tailed, ring=lsm, occupied=occupied,
                     inactive=h.inactive, factor=h.slbp, residue=ump),
)
start: dict[Stock, Quantity] = {tailed: 0 * U, occupied: 0 * U}
