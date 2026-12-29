"""OmniPath P54646 to P35568. Use the assembled alpha2-beta2-
gamma3 AMPK cohort in an optional muscle comparison. At matched
surface INSR and ATP vary active AMPK. Compare PI3K occupancy
and PIP3. Count one IRS1 across bare, singly and doubly marked
and docked states. Each marked residue costs one ATP and returns
one phosphate on removal. No inferred proteolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l01_tns2 as ref
from runs.contributions.l03_prkaa2_acc2 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdaptorPartition(Component):
    source = (
        "PMID 17459875 AMPK-dependent IRS1 Ser794 and reduced PI3K "
        "signaling. Select this context only. Assume the assembled "
        "muscle trimer transfers the mark before Y612. Model maximal "
        "inhibition of p85 access while Ser794 is occupied, retaining "
        "INSR and TNS2 unit-input 1/T marking and removal. Borrow "
        "0.4/T AMPK transfer at unit inputs from GYS1, assumed 2 T "
        "serine mark lifetime. Total hepatic counts do not set muscle "
        "inputs. No site assignment to regulatory AMPK chains."
    )
    kinase: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    tns2: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    serine: Stock = reads_amount(U)
    tyrosine: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    mark = parameter(0.4 / (U * U * T), nonnegative=True)
    prime = parameter(1 / (U * U * T), nonnegative=True)
    erase = parameter(0.5 / T, nonnegative=True)
    remove = parameter(1 / (U * T), nonnegative=True)
    inhibit = cycle(rate=mark * kinase * bare * atp,
                    per_cycle=[move(1, bare, serine), move(1, atp, adp)], publish_extent=True)
    activate = cycle(rate=prime * receptor * serine * atp,
                     per_cycle=[move(1, serine, both), move(1, atp, adp)])
    reset = cycle(rate=erase * serine, per_cycle=[move(1, serine, bare), form(1, pi)])
    expose = cycle(rate=erase * both, per_cycle=[move(1, both, tyrosine), form(1, pi)], publish_extent=True)
    deprime = cycle(rate=remove * tns2 * both, per_cycle=[move(1, both, serine), form(1, pi)])


serine = cell.stock(cytosol, "irs1_ps794", U)
both = cell.stock(cytosol, "irs1_ps794_py612", U)
parts: tuple[Component, ...] = (
    AdaptorPartition(kinase=active, receptor=ref.receptor, tns2=ref.active, bare=ref.bare,
                     serine=serine, tyrosine=ref.marked, both=both,
                     atp=ref.atp_c, adp=ref.adp_c, pi=ref.phosphate_c),
)
start: dict[Stock, Quantity] = {serine: 0 * U, both: 0 * U}
