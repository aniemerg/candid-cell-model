"""PMC3566307 supports phosphodegron-dependent recognition of
MED13 within Mediator by SCF-FBXW7. Supply only additional nuclear
phosphorylated MED13 in place of an equal unmarked input. Kinase
identity unresolved. Assume extraction coincides with tagging and
returns both core and intact MED12:cyclin C:CDK8. Leave phosphate
with protein through disposal. Omit MED13L in this pulse.

Compare matched initial modules with and without licensing for
PIC docking and CCNE1 turnover. Count one MED13 in each trimer-
associated module, tagged, engaged and disposed product. Include
docked in core and trimer balances. One charged chain package per
event. No added synthesis of SCF or proteasome.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_med12 as assembly, l07_mediator as med, l09_fbxw7 as scf
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Med13Extraction(Component):
    source = "Borrow FBXW7 client turnover at 1/T with unit ligase and donor."
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    extract = cycle(rate=transfer * ligase * donor * docked,
                    per_cycle=[move(1, docked, tagged), spend(1, donor), form(1, core), form(1, trimer)],
                    publish_extent=True)


marked, module, docked, tagged, busy, retired = states = tuple(
    cell.stock(nucleus, "fbxw7_med13_" + key, U)
    for key in ("eligible", "module", "mediator", "tagged", "proteasome", "peptides")
)
parts: tuple[Component, ...] = (
    assembly.Med13Completion(intermediate=assembly.trimer, partner=marked, complete=module).named("med13_p_join"),
    med.MediatorPartition(core=med.core, module=module, complexed=docked).named("med13_p_dock"),
    Access(pool=docked).named("med13_p_access"),
    Med13Extraction(ligase=scf.ligase, donor=scf.n.nuclear_donor, docked=docked,
                    core=med.core, trimer=assembly.trimer, tagged=tagged),
    scf.Delivery(extracted=tagged, available=scf.n.nuclear_slots, occupied=busy).named("deliver_med13"),
    scf.p.Process(bound=busy, free=scf.n.nuclear_slots, products=retired).named("process_med13"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
