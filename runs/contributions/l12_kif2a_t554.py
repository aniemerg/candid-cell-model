"""O00139. PMID 25660017 links PLK1 phosphorylation of KIF2A
Thr554 at the mother centriole to primary cilium disassembly during
cell cycle reentry. Use the SAXO1 track inventory in a nonbeating
scenario and reuse unmodified KIF2A before TTBK2 modification.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_gravin import free
from runs.contributions.l01_kif2a import active, soluble, atp_c, adp_c, phosphate_c
from runs.contributions.l12_saxo1 import exposed, lost
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BasalDisassembly(Component):
    source = (
        "Assume basal localization follows marking, with no double "
        "marking. Borrow KIF2A unit transfer and shortening rates, "
        "one ATP budget per tract removed. Use l06_ift74 one dimer "
        "allotment per tract and assume rapid return to cytosol. "
        "Lost denotes a vacancy. Assume pooled phosphatase activity "
        "gives a 4 T residence before return to the free motor pool."
    )
    kinase: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    vacancy: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    target = cycle(rate=transfer * kinase * motor * atp,
                   per_cycle=[move(1, motor, marked), move(1, atp, adp)])
    disassemble = cycle(rate=activity * marked * track * atp,
                        per_cycle=[move(1, track, vacancy), form(1, recovered),
                                   move(1, atp, adp), form(1, pi)], publish_extent=True)
    release = cycle(rate=reset * marked,
                    per_cycle=[move(1, marked, motor), form(1, pi)])


marked = cell.stock(cytosol, "mother_centriole_kif2a_pt554", U)
parts: tuple[Component, ...] = (
    BasalDisassembly(kinase=free, motor=active, marked=marked, track=exposed, vacancy=lost,
                     recovered=soluble, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
# Vary PLK1 at equal motor. Compare IFT74 reload and cytoplasmic
# shortening. Count marked with active and Ser135 forms, one Pi retained.
start: dict[Stock, Quantity] = {marked: 0 * U}
