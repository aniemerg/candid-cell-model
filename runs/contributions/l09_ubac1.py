"""Q9BSL1. PMIDs 15531880 and 16227581 support G1 cytosolic
p27 degradation by KPC1:KPC2 and KPC2 binding to the proteasome.
Assume newly translated unbound p27 is eligible during an optional
early G1 window. This extends the assignment from exported p27.
Compare subsequent nuclear CDK2 inhibition at fixed PUM1 and RNA.
Keep Thr187-dependent nuclear disposal separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_pum1 import p27
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KpcHandoff(Component):
    source = (
        "Assume one p27 per RNF123-UBAC1, retaining the complete "
        "ligase through delivery. Borrow FEM1A binding, escape and "
        "package transfer rates and one T delivery at unit free slots. "
        "UBAC1 mediates transfer to 26S. RNF123 confers ligase activity."
    )
    ligase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * substrate * ligase,
                 per_cycle=[move(1, substrate, held), spend(1, ligase)])
    release = cycle(rate=escape * held,
                    per_cycle=[move(1, held, substrate), form(1, ligase)])
    tag = cycle(rate=transfer * held * donor,
                per_cycle=[move(1, held, loaded), spend(1, donor)])
    deliver = cycle(rate=delivery * loaded * slot,
                    per_cycle=[move(1, loaded, busy), form(1, ligase), spend(1, slot)],
                    publish_extent=True)


ligase, held, loaded, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "active_rnf123_ubac1", "kpc_p27", "kpc_ub_p27", "proteasome_kpc_p27", "kpc_p27_peptide_units",
    )
)
# Held and loaded count in KPC. All four client states extend the p27
# ledger. Busy withholds one slot until processing releases it.
parts: tuple[Component, ...] = (
    KpcHandoff(ligase=ligase, substrate=p27, held=held, donor=donor, loaded=loaded,
               slot=free, busy=busy),
    Access(pool=p27).named("cytosolic_p27_access"),
    Access(pool=ligase).named("kpc_access"),
    Access(pool=held).named("held_kpc_access"),
    Process(bound=busy, free=free, products=products).named("process_kpc_p27"),
    synthesis(ligase, 0 * U / T, source="Conditional early G1 KPC pulse."),
    degradation(ligase, 0.1 / T, source="Borrow free FEM1A lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ligase, held, loaded, busy, products)}
