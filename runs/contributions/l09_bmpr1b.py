"""OPM-O00238-Q99717. PMID 16716349 motivates GDF5 signaling
via BMPR1B in human umbilical vein smooth muscle. Resolve SMAD5
as one member of the grouped response. Assume one GDF5 dimer per
preassembled BMPR1B/BMPR2 receptor unit with two type I chains.
Use the BMP2 outside-stock convention. Compare nuclear SMAD5/4
occupancy with the same SMAD5 input and varying GDF5.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_sostdc1 import SmadActivation
from runs.contributions.l09_smad5 import resting, marked, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GDF5Capture(Component):
    source = (
        "Borrow BMP2 encounter and release. Buffer type II receptor "
        "priming and reset over one engagement. Allow retirement only "
        "after release. Count bound once in each receptor and ligand total."
    )
    ligand: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=binding * ligand * available,
                   per_cycle=[move(1, available, engaged), spend(1, ligand)])
    detach = cycle(rate=release * engaged,
                   per_cycle=[move(1, engaged, available), form(1, ligand)])


class ALK6Response(SmadActivation):
    source = (
        "Borrow two ATP per dual SMAD5 mark. Assume independent "
        "type I chains each matching ALK2 0.5/T at unit ATP and "
        "SMAD5. Share substrate with ALK2 under a 2/T ceiling."
    )


gdf5 = cell.stock(cytosol, "gdf5_dimer_outside", U)
available = cell.stock(cytosol, "surface_bmpr1b_bmpr2_units", U)
engaged = cell.stock(cytosol, "gdf5_bmpr1b_bmpr2_units", U)
parts: tuple[Component, ...] = (
    GDF5Capture(ligand=gdf5, available=available, engaged=engaged),
    ALK6Response(active=engaged, substrate=resting, product=marked, atp=atp_c, adp=adp_c),
    Access(pool=available).named("bmpr1b_surface_access"),
    synthesis(available, 0 * U / T, source="Optional receptor pulse."),
    degradation(available, 0.1 / T, source="Assume free lifetime of ten ligand dwell times."),
)
start: dict[Stock, Quantity] = {gdf5: 0 * U, available: 0 * U, engaged: 0 * U}
