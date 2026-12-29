"""At fixed NOP58 compare U3 assembly and large rRNA release by DDX51.
Use a separate early LSU precursor pulse before the remainder pool.
Released U8 retains NOP58 and can bind another precursor. Count one
NOP58 per occupied or released U8 complex in addition to U3 states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l06_ddx51 import occupied, u8
from runs.contributions.l10_nop58 import nop58
from runs.nuclear_inventory import cell, nucleus


class U8Assembly(Component):
    source = (
        "Q9Y2X3 PMID 15574333 and 19620283 box C/D snoRNA biogenesis. "
        "Resolve U8 assembly without assuming promoter control from TAF9 "
        "binding. Assume all other core partners present, untagged NOP58 "
        "competent, one limiting copy per particle. Borrow U3 basal "
        "1/(U T) for assembly and docking. Closed cohort. Hepatocyte "
        "half-lives 219.965 and 224.214 h PMID 29449567 do not set T."
    )
    protein: Stock = reads_amount(U)
    transcript: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=capture * protein * transcript,
                     per_cycle=[spend(1, protein), move(1, transcript, complete)])
    dock = cycle(rate=capture * complete * substrate,
                 per_cycle=[spend(1, complete), move(1, substrate, bound)], publish_extent=True)


transcript = cell.stock(nucleus, "u8_without_nop58", U)
substrate = cell.stock(nucleus, "large_rrna_before_u8", U)
parts: tuple[Component, ...] = (
    U8Assembly(protein=nop58, transcript=transcript, complete=u8, substrate=substrate, bound=occupied),
)
start: dict[Stock, Quantity] = {transcript: 0 * U, substrate: 0 * U}
