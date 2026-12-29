"""R-HSA-2024084. Select the GPC3 cohort delivered with IHH via
l02_ihh_gpc3 (PMID 22467855). LRP1 has already returned. Assume
one accessible chain with preexisting terminal GlcNS per internalized
core. Count core and lipidated ligand in bound and stub even after
distal release. No additional credit for other chains or lipids.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_ihh_gpc3 import inside, lysosome
from runs.contributions.l02_hpse_lysosome import active, sulfated
from runs.nuclear_inventory import cell


class GlypicanCleavage(Component):
    source = (
        "PMID 26575439 HPSE endoglycosidase activity. Borrow perlecan "
        "handoff to SGSH, one 8/50 kDa heterodimer per chain and "
        "1 T encounter at unit input then 1 T cleavage. Water buffered."
    )
    cargo: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    cleave = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=bind * enzyme * cargo, per_cycle=[move(1, cargo, occupied), spend(1, enzyme)])
    release = cycle(rate=cleave * occupied,
                    per_cycle=[move(1, occupied, remainder), form(1, enzyme), form(1, distal)],
                    publish_extent=True)


held = cell.stock(lysosome, "hpse_gpc3_ihh", U)
stub = cell.stock(lysosome, "gpc3_ihh_hs_stub", U)
parts: tuple[Component, ...] = (
    GlypicanCleavage(cargo=inside, enzyme=active, occupied=held, remainder=stub, distal=sulfated),
)
start: dict[Stock, Quantity] = {held: 0 * U, stub: 0 * U}
