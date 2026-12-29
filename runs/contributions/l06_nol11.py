"""UPB-P22087-Q9H8H0. Human NOL11 associates with fibrillarin in a
transcription-dependent processome (PMID 22916032). Resolve assembly
on a new 47S, without assuming direct binding. Compare matched free
NOL11 pulses after moving part of the available SSU sets into partial.
Follow MTR4 cleavage and competing H2A methylation. Each completed set
retains NOL11 and its FBL complement through recycling. Count one 47S
in the captured set, one FBL allotment in the committed U3 module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l04_utpa import captured
from runs.contributions.l05_fbl import active
from runs.contributions.l07_sl1 import pre_rrna
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Nol11Assembly(Component):
    source = (
        "PMID 34516797, human processome. Assume other U3 factors "
        "prepositioned, one limiting FBL allotment drawn from the "
        "competent nucleolar pool and one NOL11 per set. Use the "
        "l06_wdr75 encounter at 0.25 U and 1 T completion at unit "
        "47S and FBL. Hepatocyte lifetimes lack conversion to T."
    )
    partial: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    fibrillarin: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    assembly = parameter(4 / (U * T), nonnegative=True)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=assembly * partial * factor,
                  per_cycle=[move(1, partial, primed), spend(1, factor)])
    capture = cycle(rate=encounter * primed * fibrillarin * precursor,
                    per_cycle=[move(1, primed, ready), spend(1, fibrillarin), spend(1, precursor)],
                    publish_extent=True)


partial = cell.stock(nucleus, "ssu_sets_lacking_nol11_fbl", U)
primed = cell.stock(nucleus, "nol11_ssu_sets_lacking_fbl", U)
free = cell.stock(nucleus, "free_nol11", U)
parts: tuple[Component, ...] = (
    Nol11Assembly(partial=partial, factor=free, primed=primed, fibrillarin=active,
                  precursor=pre_rrna, ready=captured),
    Access(pool=free).named("nol11_access"),
    Access(pool=active).named("nucleolar_fbl_access"),
    synthesis(free, 0 * U / T, source="Optional input for partial sets only."),
    degradation(free, 0.1 / T, source="Borrow the 10 T free FBL lifetime."),
)
start: dict[Stock, Quantity] = {partial: 0 * U, primed: 0 * U, free: 0 * U}
