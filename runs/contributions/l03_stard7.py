"""Q9NQZ5 RHEA:38571 PMID 29301859, PMC5813258. Select the
PARL-processed, IMS-retained STARD7 cohort. Treat MBOAT2 oleoyl
PC as one accessible species, without inferring acyl selectivity.
Separate ER contact exchange and outer membrane leaflet mixing
from carrier-mediated PC transfer between mitochondrial membranes.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_pink1 import parl
from runs.contributions.l06_scd5 import pc
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PCTransfer(Component):
    source = (
        "Assume equal accessible leaflet capacities for a dilute tracer. "
        "Choose 2 T passive contact exchange and 1 T exchange at unit "
        "mature STARD7. Borrow unit PARL processing time from PINK1. "
        "Ignore cleaved fragment and cytosol-directed cohort."
    )
    protease: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    process = parameter(1 / (U * T), nonnegative=True)
    contact = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    cleavage = flow(source=precursor, target=carrier, rate=process * protease * precursor)
    # Reactome R-HSA-9956308, PMID 28821867 reports OMM-associated
    # StarD7 in HepG2 and HEPA-1. Test this localization separately
    # from the PARL-processed IMS cohort. Assume symmetric dilute
    # transfer matching background mixing at 1 U surface carrier.
    shuttle = parameter(0.5 / (U * T), nonnegative=True)
    _mixing = contact + shuttle * surface
    feed = flow(source=er, target=outer, rate=_mixing * er, publish_total=True)
    back = flow(source=outer, target=er, rate=_mixing * outer, publish_total=True)
    deliver = flow(source=outer, target=inner, rate=exchange * carrier * outer, publish_total=True)
    return_pc = flow(source=inner, target=outer, rate=exchange * carrier * inner, publish_total=True)


precursor, active, outer, inner = (
    cell.stock(matrix, name, U) for name in (
        "imported_stard7_before_parl", "ims_stard7", "omm_oleoyl_pc", "imm_oleoyl_pc",
    )
)
surface = cell.stock(cytosol, "omm_exposed_stard7", U)
route = PCTransfer(surface=surface, protease=parl, precursor=precursor, carrier=active, er=pc, outer=outer, inner=inner)
parts: tuple[Component, ...] = (
    route, Access(pool=outer).named("outer_membrane_oleoyl_pc_access"),
    degradation(surface, 0.05 / T, source="Closed surface pulse, assume 20 T residence."),
    synthesis(precursor, 0.05 * U / T, source="Effective import for one U mature carrier."),
)
# Vary PARL at fixed oleoyl PC synthesis. Inner uptake reduces backflow
# to ER. Sum ER, outer and inner PC to recover MBOAT2 output.
start: dict[Stock, Quantity] = {surface: 0 * U, precursor: 0 * U, active: 0 * U, outer: 0 * U, inner: 0 * U}
