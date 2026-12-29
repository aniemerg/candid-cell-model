"""Let ESCRT-II compete for the optional endosomal pulse before retrieval.

Assume that this particular pulse is ubiquitin-tagged and accessible to
both routes. Include selected, committed and delivered cargo in the l11_vps26b five-state balance.
Commitment means sequestration toward degradation, not proteolysis.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l11_vps26b import eligible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EscrtAssembly(Component):
    source = (
        "Human ESCRT-II crystal structures, Mol Cell PII S1534580708001676: "
        "two VPS25, one VPS22 and one VPS36. Assume a preassembled VPS22/36 "
        "core and cooperative loading of both arms in one step. Ignore new "
        "subunit supply over the pulse. At one U free VPS25 use 1/T loading "
        "and 0.25/T release to favor intact complexes while allowing reuse."
    )
    arms: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    assemble = cycle(
        rate=binding * arms * arms * core,
        per_cycle=[spend(2, arms), spend(1, core), form(1, complex_pool)],
    )
    dissociate = cycle(
        rate=release * complex_pool,
        per_cycle=[spend(1, complex_pool), form(2, arms), form(1, core)],
    )


class EndosomalCommitment(Component):
    source = (
        "Q9BRG1 row 648201 (NAS). Select cargo with rapid scaffold reuse. "
        "ESCRT-III processing follows in l11_vps4a. "
        "ESCRT-I recognition is implicit. At 0.25 U complex "
        "match the initial 0.25/T VPS26B capture hazard. Its existing access "
        "policy allocates the pulse between all three competing destinations."
    )
    scaffold: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    sorting = parameter(1 / (U * T), nonnegative=True)
    divert = flow(source=cargo, target=committed, rate=sorting * scaffold * cargo, publish_total=True)


vps25 = cell.stock(cytosol, "free_vps25", U)
core = cell.stock(cytosol, "vps22_vps36_core", U)
assembled = cell.stock(cytosol, "assembled_escrt_ii", U)
selected = cell.stock(cytosol, "escrt_selected_endosomal_cargo", U)
committed = cell.stock(cytosol, "escrt_committed_endosomal_cargo", U)
assembly = EscrtAssembly(arms=vps25, core=core, complex_pool=assembled)
sorting = EndosomalCommitment(scaffold=assembled, cargo=eligible, committed=selected)
parts: tuple[Component, ...] = (assembly, sorting)
# At most 0.25 U complexes from this VPS25 supply despite twice as many cores.
start: dict[Stock, Quantity] = {vps25: 0.5 * U, core: 0.5 * U, assembled: 0 * U, selected: 0 * U, committed: 0 * U}
