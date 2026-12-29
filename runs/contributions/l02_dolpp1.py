"""Q86YN1 RHEA:14385 R-HSA-446200. DOLPP1 closes the ER carrier loop.

Distinguish the PP-Dol left on the lumenal face by OST from the Dol-P
released by individual mannose and glucose additions. Hydrolysis yields
one lumenal phosphate for existing glucose-6-phosphate exchange. Allow
net return of the monophosphate to the DPAGT1, DPM and ALG5 pool
after a delay. No assignment of the return transporter or energy cost.
See doi:10.4137/LPI.S31784 for ER leaflet topology.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l02_ost import carrier
from runs.contributions.l06_minpp1 import pi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DolicholRecovery(Component):
    source = (
        "Assume low surface coverage, 1 T mean hydrolysis at unit "
        "enzyme and effective 1 T net return matching ALG5 donor "
        "delivery scale. Buffer water and protons."
    )
    enzyme: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    lumenal: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    transport = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=activity * enzyme * diphosphate,
        per_cycle=[move(1, diphosphate, lumenal), form(1, phosphate)],
        publish_extent=True,
    )
    recycle = flow(source=lumenal, target=available, rate=transport * lumenal, publish_total=True)


active = cell.stock(cytosol, "er_active_dolpp1", U)
lumenal = cell.stock(cytosol, "er_lumenal_recovered_dol_p", U)
parts: tuple[Component, ...] = (
    DolicholRecovery(enzyme=active, diphosphate=carrier, lumenal=lumenal,
                     available=dol_p, phosphate=pi),
    synthesis(active, 0.1 * U / T, source="Assume steady ER delivery at unit abundance."),
    degradation(active, 0.1 / T, source="Borrow ALG5 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, lumenal: 0 * U}
