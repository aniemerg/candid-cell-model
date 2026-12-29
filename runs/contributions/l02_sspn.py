"""Partition Golgi DAG1 between generic export and muscle complex delivery.

Reactome R-HSA-9913332. The existing ligand-competent alpha cohort
counts associated alpha/beta pairs after ER cleavage. Assume late
Golgi capture after matriglycan processing for this subset. PMC3855351
supports skeletal muscle alpha/beta/gamma/delta sarcoglycan and SSPN
oligomers. Count a preassembled quartet and one SSPN docking unit
per DAG1 pair, leaving SSPN copy number open. PMIDs 10651799 and
10942431 motivate subcomplex assembly. Order is illustrative.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_dystroglycan import golgi_stock, ready
from runs.contributions.l11_copii import SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MuscleAssembly(Component):
    source = (
        "Finite stable partner pulses. Use the 0.5/T generic delivery hazard "
        "at unit partner amounts for both binding steps. Allow simultaneous "
        "demands up to 1/T. Retain assembled arrivals at the sarcolemma "
        "during this window, without assuming dystrophin recruitment."
    )
    quartet: Stock = reads_amount(U)
    span: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    limit = parameter(1 / T, nonnegative=True)
    access = share(pair, capacity=limit * pair, grant=proportional)
    bind = cycle(rate=association * quartet * span,
                 per_cycle=[move(1, quartet, scaffold), spend(1, span)])
    assemble = cycle(rate=capture * scaffold * pair,
                     per_cycle=[move(1, pair, assembled), spend(1, scaffold)], publish_extent=True)


quartet = golgi_stock("muscle_sarcoglycan_quartet")
span = golgi_stock("sspn_unit")
scaffold = golgi_stock("sgc_sspn")
assembled = golgi_stock("sgc_sspn_dag1")
surface = cell.stock(cytosol, "sarcolemma_sgc_sspn_dag1", U)
assembly = MuscleAssembly(quartet=quartet, span=span, scaffold=scaffold, pair=ready, assembled=assembled).named("sspn_muscleassembly")
delivery = SurfaceDelivery(arrived=assembled, exposed=surface).named("muscle_complex_delivery")
parts: tuple[Component, ...] = (assembly, delivery)
# Pulse core M3 and quartet with or without SSPN. Compare generic cargo
# arrivals. Add assembled and surface to the original DAG1 cohort balance.
start: dict[Stock, Quantity] = {
    quartet: 0 * U, span: 0 * U, scaffold: 0 * U, assembled: 0 * U, surface: 0 * U,
}
