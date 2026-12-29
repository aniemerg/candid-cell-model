"""For a fixed PLC pulse compare DGKA ATP use with and without DAGLA.
New DAG plus PA and 2-MAG counts the PLC-derived glycerol backbones.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share,
)
from runs.contributions.l05_bdkrb2 import dag
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SurfaceDagLipase(Component):
    source = (
        "R03 Q9Y4D2 GO:0046340. Bisogno et al PMID 14610053, recombinant "
        "DAG lipases, and UniProt Q9Y4D2 support sn-1 cleavage with little "
        "MAG hydrolysis. Surface DAG lacks acyl identities so count generic "
        "2-MAG and released acid, with water implicit. Assume compatible "
        "fraction folded into 0.5/(U T) and shared access cap 2/T."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    hydrolysis = cycle(rate=activity * active * substrate,
                       per_cycle=[move(1, substrate, mono), form(1, acid)],
                       publish_extent=True)


active = cell.stock(cytosol, "surface_active_dagla", U)
mono = cell.stock(cytosol, "surface_2_monoacylglycerol", U)
acid = cell.stock(cytosol, "dagla_unresolved_sn1_fatty_acid", U)
parts: tuple[Component, ...] = (
    SurfaceDagLipase(active=active, substrate=dag, mono=mono, acid=acid),
    synthesis(active, 0.1 * U / T, source="Assume effective surface delivery for 1 U DAGLA."),
    degradation(active, 0.1 / T, source="Assume 10 T mean surface lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, mono: 0 * U, acid: 0 * U}
