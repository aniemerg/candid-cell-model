"""PMC11724297. Reconstituted SAGA HAT module includes human
TADA2B, SGF29, KAT2A and mouse TADA3. Assume corresponding human
partner requirements. Resolve matched allotments upstream of the
TAF5L trimer, with TADA3 in the residual set. This is bookkeeping,
not a physical order of recruitment. KAT2A still arrives by exchange
with ATAC. Do not charge preassembled inputs again.

Replace l07_taf9.remainder with equal residual sets and free SGF29.
Vary TADA2B at matched TAF and ATAC input. Follow SGF29 remaining
for PCAF, shared TAF10 and K9 acetylation. One TADA2B and SGF29
remain in each reserved set through completion and subsequent
enzyme exchange. No additional catalyst supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_sgf29 import reader
from runs.contributions.l07_taf9 import remainder
from runs.nuclear_inventory import cell, nucleus


class SagaHatPartners(Component):
    source = "Match TAF9 commitment at unit inputs. Assume stable reservations over the pulse."
    ada: Stock = reads_amount(U)
    sgf: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    reserved: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    commit = cycle(rate=capture * ada * sgf * rest,
                   per_cycle=[spend(1, ada), spend(1, sgf), spend(1, rest), form(1, reserved)],
                   publish_extent=True)


free = cell.stock(nucleus, "free_tada2b", U)
rest = cell.stock(nucleus, "saga_taf9_remainder_missing_tada2b_sgf29", U)
parts: tuple[Component, ...] = (
    SagaHatPartners(ada=free, sgf=reader, rest=rest, reserved=remainder),
)
start: dict[Stock, Quantity] = {free: 0 * U, rest: 0 * U}
