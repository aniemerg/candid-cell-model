"""Resolve reversible CAD chemistry for a carbamoyl aspartate pulse.

P27708 GO:0004151 and doi:10.1002/pro.4158 support reversible DHO
domain activity. Keep l01_aspg.entry as a lumped source of completed
DHO. Only free intermediates enter this reversible pair, without
recharging ATP or duplicating CAD supply. Assume equal coefficients
pending pH calibration. Human Reactome R-HSA-73569 places DHODH at
the inner membrane with access to cytosolic substrate. Use the matrix
interface for its membrane pool as for respiratory complex III.
At unit enzyme and Q choose equal 1/T oxidation and ring opening
to expose competition. Water and proton exchange are implicit."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import proportional, share
from runs.expression_inventory import matrix
from runs.contributions.l01_aspg import cad, dho
from runs.contributions.l10_respiration import ubiquinol, ubiquinone


class RingExchange(Component):
    source = __doc__
    cad: Stock = reads_amount(U)
    dho: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    carbamoyl: Stock = reads_amount(U)
    dhodh: Stock = reads_amount(U)
    orotate: Stock = reads_amount(U)
    cyclization = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(dho, capacity=ceiling * dho, grant=proportional)
    close_ring = cycle(
        rate=cyclization * cad * carbamoyl,
        per_cycle=[spend(1, carbamoyl), form(1, dho)], publish_extent=True,
    )
    open_ring = cycle(
        rate=hydrolysis * cad * dho,
        per_cycle=[spend(1, dho), form(1, carbamoyl)], publish_extent=True,
    )
    oxidize = cycle(
        rate=oxidation * dhodh * dho * q,
        per_cycle=[spend(1, dho), spend(1, q), form(1, orotate), form(1, qh2)],
        publish_extent=True,
    )


carbamoyl = cell.stock(cytosol, "carbamoyl_aspartate", U)
dhodh = cell.stock(matrix, "inner_membrane_dhodh", U)
orotate = cell.stock(cytosol, "orotate", U)
reaction = RingExchange(
    cad=cad,
    dho=dho,
    q=ubiquinone,
    qh2=ubiquinol,
    carbamoyl=carbamoyl,
    dhodh=dhodh,
    orotate=orotate,
)
# RH-87711. Measured: non-dividing primary human hepatocyte DHODH
# half-lives 306.63 and 201.71 h (Mathieson et al., PMID 29449567, row
# 1223, gene-level). Mean on a 10 min per T clock, replacing an assumed
# 10 T lifetime. The two replicates differ by half, so this is the
# weakest of the hepatocyte pairs used in this cell. The FMN-loading
# cohort of l03_dhodh_fmn still joins this pool and leaves with it.
loss = 0.693147 / (254.17 * 6 * T)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(dhodh, loss * (1 * U), source="Assume balanced supply at 1 U active enzyme."),
    degradation(dhodh, loss, source="Measured hepatocyte half-life, PMID 29449567 row 1223."),
)
start: dict[Stock, Quantity] = {
    carbamoyl: 0 * U,
    dhodh: 1 * U,
    orotate: 0 * U,
}
