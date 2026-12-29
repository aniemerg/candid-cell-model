"""Compare U3 supply and U8 access at fixed NOP58 and variable BCD1.
Each occupied intermediate holds one BCD1 and one NOP58. Delivery
returns BCD1 and leaves NOP58 with the reusable SSU processing set.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_nop58 import nop58, u3, available
from runs.nuclear_inventory import cell, nucleus


class PreSnoRNP(Component):
    source = (
        "Q9NWK9, PMID 17636026 human pre-snoRNP association and U3 "
        "accumulation. Assume a BCD1-assisted branch alongside basal "
        "assembly, one limiting BCD1 per NOP58 site and other factors "
        "including RUVBL1/2 buffered. Resolve capture, U3 engagement "
        "and nucleolar delivery within the nuclear ledger. Borrow basal "
        "U3 unit-input rates, reversible loading and 1 T delivery. "
        "No promoter effect inferred from TAF9 association."
    )
    factor: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    transport = parameter(1 / T, nonnegative=True)
    load = cycle(rate=binding * factor * protein,
                 per_cycle=[move(1, factor, loaded), spend(1, protein)])
    abort = cycle(rate=release * loaded,
                  per_cycle=[move(1, loaded, factor), form(1, protein)])
    recruit = cycle(rate=binding * loaded * precursor,
                    per_cycle=[move(1, loaded, carrier), spend(1, precursor)])
    deliver = cycle(rate=transport * carrier,
                    per_cycle=[move(1, carrier, delivered), form(1, factor)], publish_extent=True)


free, loaded, carrier = (
    cell.stock(nucleus, name, U) for name in ("free_znhit6", "znhit6_nop58", "znhit6_u3_particle")
)
route = PreSnoRNP(factor=free, protein=nop58, loaded=loaded, precursor=u3,
                  carrier=carrier, delivered=available)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {free: 0 * U, loaded: 0 * U, carrier: 0 * U}
