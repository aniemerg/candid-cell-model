"""PMID 24440334: nuclear MICAL2 promotes actin disassembly and
lowers nuclear G-actin. Test transient depletion of export-competent
monomer by withdrawal into an oxidized cohort, with subsequent fate
unresolved. Compare XPO6 throughput as enzyme import varies. Count
nuclear ACTB as monomer, polymer, oxidized and all profilin pairs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l01_xpo6 import actin
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mical2 import writer, nadph, nadp, oxygen
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class NuclearActinOxidation(Component):
    source = (
        "Conditional nuclear targeting at 0.5/T when enabled. Assume "
        "existing filament ends with 1/T addition and 0.5/T return "
        "and actin nucleotide buffered as for XPO6. Borrow cytosolic "
        "MICAL2 single R-sulfoxide oxidation 0.5/(U³ T), rapid oxygen "
        "and NADP(H) exchange, buffered water and protons. Follow only "
        "the early interval before repair or oxidized cargo export."
    )
    available: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    entry = parameter(0 / T, nonnegative=True)
    extension = parameter(1 / T, nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    enter = flow(source=available, target=nuclear, rate=entry * available)
    grow = flow(source=monomer, target=polymer, rate=extension * monomer)
    shrink = flow(source=polymer, target=monomer, rate=escape * polymer)
    release = cycle(rate=activity * nuclear * polymer * donor * oxygen,
                    per_cycle=[move(1, polymer, modified), move(1, donor, spent), spend(1, oxygen)],
                    publish_extent=True)


enzyme, polymer, modified = (cell.stock(nucleus, name, U) for name in (
    "active_nuclear_mical2", "nuclear_filament_actb", "nuclear_oxidized_actb",
))
parts: tuple[Component, ...] = (
    NuclearActinOxidation(available=writer, nuclear=enzyme, monomer=actin, polymer=polymer,
                          modified=modified, donor=nadph, spent=nadp, oxygen=oxygen),
    Access(pool=writer).named("mical2_import_access"),
    Access(pool=actin).named("nuclear_actb_access"),
    Access(pool=polymer).named("nuclear_filament_access"),
    degradation(enzyme, 0.1 / T, source="Borrow cytosolic MICAL2 lifetime. Import supplies nuclear enzyme."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, polymer, modified)}
