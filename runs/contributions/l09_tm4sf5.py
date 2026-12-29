"""O14894, PMID 30956113. Conditional hepatic lysosome cohort.
Follow one lumenal arginine through TM4SF5 recognition and transfer
to cytosol. Reuse membrane-associated mTORC1 only, leaving Rag
licensing intact. Its physical association is not an extra kinase
reaction. The cytosolic product enters existing arginine metabolism.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_arg1 import arginine
from runs.contributions.l06_gator import active
from runs.contributions.l09_ppt1 import carrier, lysosome
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ArgSensor(Component):
    source = (
        "Assume one TM4SF5, carrier and mTORC1 equivalent per "
        "transport event with rapid partner association. Borrow 1 T "
        "unit encounter and turnover from leucine recovery and "
        "2 T sensor residence. Assume permissive gradient. Occupied "
        "carrier pauses leucine recovery until discharge. No conversion "
        "of free SLC38A9 Km to sensor affinity."
    )
    sensor: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    mtor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    output: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * sensor * lumen,
                    per_cycle=[move(1, sensor, loaded), spend(1, lumen)])
    release = cycle(rate=off * loaded, per_cycle=[move(1, loaded, sensor), form(1, lumen)])
    assemble = cycle(rate=assembly * loaded * carrier * mtor,
                     per_cycle=[move(1, loaded, complexed), spend(1, carrier), spend(1, mtor)])
    export = cycle(rate=transit * complexed,
                   per_cycle=[move(1, complexed, sensor), form(1, carrier), form(1, mtor), form(1, output)],
                   publish_extent=True)


sensor, lumen, loaded, complexed = (
    cell.stock(lysosome, name, U) for name in
    ("available_tm4sf5", "free_arginine", "tm4sf5_arg", "tm4sf5_arg_slc38a9_mtorc1")
)
parts: tuple[Component, ...] = (
    ArgSensor(sensor=sensor, lumen=lumen, loaded=loaded, carrier=carrier,
              mtor=active, complexed=complexed, output=arginine),
    Access(pool=carrier).named("slc38a9_recruitment_access"),
    Access(pool=sensor).named("tm4sf5_access"),
    Access(pool=loaded).named("tm4sf5_arg_access"),
    synthesis(sensor, 0 * U / T, source="Optional lysosomal sensor cohort."),
    degradation(sensor, 0.1 / T, source="Assume same free lifetime as SLC38A9."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sensor, lumen, loaded, complexed)}
