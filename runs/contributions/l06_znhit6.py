"""Compare U3 supply and U8 access at fixed NOP58 and variable BCD1.
Each occupied intermediate holds one BCD1 and one NOP58. Delivery
returns BCD1 and leaves NOP58 with the reusable SSU processing set.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_fbl import active as fbl
from runs.contributions.l09_turnover import Access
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


class Bcd1CoreLoading(Component):
    source = (
        "Q9NWK9, P22087. PMID 17636026 identifies a pre-snoRNP "
        "association, PMID 34516797 supports U3 processome membership. "
        "Resolve the last FBL allotment before BCD1 release, with no "
        "direct ZNHIT6-FBL contact or methylation implied. Assume "
        "one T for each step at unit partners as in PreSnoRNP."
    )
    module: Stock = reads_amount(U)
    incomplete: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    fibrillarin: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    recruit = cycle(rate=route.binding * module * incomplete,
                    per_cycle=[move(1, incomplete, pending), spend(1, module)])
    complete = cycle(rate=route.binding * fibrillarin * pending,
                     per_cycle=[move(1, pending, assembled), spend(1, fibrillarin)],
                     publish_extent=True)


# Replace some l10_nop58.u3 sets by the FBL-limited cohort.
# Pending retains both BCD1 and NOP58. FBL stays in the reusable set.
# Vary BCD1 and follow available sets and FBL-dependent H2A marking.
incomplete = cell.stock(nucleus, "u3_sets_lacking_nop58_fbl", U)
pending = cell.stock(nucleus, "znhit6_nop58_u3_lacking_fbl", U)
parts += (
    Access(pool=loaded).named("znhit6_nop58_access"),
    Bcd1CoreLoading(module=loaded, incomplete=incomplete, pending=pending,
                    fibrillarin=fbl, assembled=carrier),
)
start.update({incomplete: 0 * U, pending: 0 * U})
