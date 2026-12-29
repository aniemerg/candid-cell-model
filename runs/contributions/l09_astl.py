"""A mature oocyte-specific surface cohort. Absent in the reference run.

The queue's aspartic classification follows Q6HA08 ISS 483874, but the
cited mouse study (PMID 22472438) identifies an astacin metalloenzyme.
Use GO:0004222 (483868), zinc binding (483872) and cortical granule
localization (483898). Borrow ZP2 as a putative human client from the
mouse evidence, consistent with reviewed UniProt Q6HA08. Only account
for protein state. No developmental outcome inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CorticalRelease(Component):
    source = (
        "PMID 10049563, mature mouse egg calcium-dependent exocytosis. "
        "Use calcium as a signal without net consumption. Assume one T "
        "release time at unit calcium and immediate catalytic availability "
        "with zinc prebound. Count clipped material in ZP2 equivalents "
        "at 1 T mean conversion time per unit exposed enzyme."
    )
    stored: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    clipped: Stock = reads_amount(U)
    secretion = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    release = flow(source=stored, target=active, rate=secretion * stored * signal)
    cleave = flow(source=intact, target=clipped, rate=activity * active * intact, publish_total=True)


# Follow the membrane indexing of l09_ctsz. Exposed ASTL and coat material
# are outside the membrane and never enter cytosolic protease stocks.
stored = cell.stock(cytosol, "granule_astl", U)
active = cell.stock(cytosol, "exposed_astl", U)
intact = cell.stock(cytosol, "surface_intact_zp2", U)
clipped = cell.stock(cytosol, "surface_clipped_zp2", U)
cortical = CorticalRelease(stored=stored, signal=calcium, active=active, intact=intact, clipped=clipped)
parts: tuple[Component, ...] = (
    cortical,
    synthesis(stored, 0 * U / T, source="Pre-existing mature granules only."),
    degradation(active, 0.1 / T, source="Borrow illustrative 10 T exposed CTSZ lifetime."),
)
start: dict[Stock, Quantity] = {stored: 0 * U, active: 0 * U, intact: 0 * U, clipped: 0 * U}
