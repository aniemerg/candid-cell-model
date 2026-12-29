"""Q8ND04, PMID 33205750. Resolve the proposed SMG8:SMG9
assembly intermediate as a second entry into the existing inhibited
trimer. Assume one assembly-competent SMG1 precursor per pair and
no kinase activity from that precursor alone. Use the existing
SMG9 dissociation route. Its partner set contains both SMG8 and
SMG1, so no additional subunit is released here upon disassembly.

Compare fixed free SMG9, SMG1 precursor and qualifying RNA with or
without excess SMG8. Count pair, residual partner set, inhibited,
active and UPF1-docked states in SMG8 totals, including existing
active supply and loss. Follow UPF1 marking and SMG6 recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_smg9 as assembly
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SmgTrimer(Component):
    source = "Borrow 1 T capture at unit partners from SMG9 assembly and 2 T binary residence."
    pair: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    complete = cycle(rate=assembly.reaction.binding * pair * precursor,
                     per_cycle=[spend(1, pair), spend(1, precursor), form(1, inhibited)],
                     publish_extent=True)


free = cell.stock(cytosol, "unpaired_smg8", U)
pair = cell.stock(cytosol, "smg8_smg9", U)
precursor = cell.stock(cytosol, "smg1_assembly_precursor", U)
parts: tuple[Component, ...] = (
    CapPartner(cap=free, partner=assembly.smg9, occupied=pair,
               association=1 / (U * T)).named("smg8_smg9_binding"),
    Access(pool=assembly.smg9).named("smg9_access"),
    Access(pool=pair).named("smg8_smg9_access"),
    SmgTrimer(pair=pair, precursor=precursor, inhibited=assembly.inhibited),
)
start: dict[Stock, Quantity] = {free: 0 * U, pair: 0 * U, precursor: 0 * U}
