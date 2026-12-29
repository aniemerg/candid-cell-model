"""Connect extracellular plasminogen use to initial collagenase processing.
Compare partial and mature MMP1 as PLAU varies at fixed proMMP1.
Count complex once in each chain total and one piece per initiation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_plau import product as plasmin
from runs.contributions.l06_mmp1 import intermediate
from runs.contributions.l06_tysnd1 import MatrixProcessing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PlasminInitiation(MatrixProcessing):
    source = (
        "R-HSA-1592316, PMID 2176865. Select plasmin from the human "
        "skin cell cascade in PMID 2468156. Collapse initial clipped "
        "forms upstream of self-processing. Assume 1/(U T) capture "
        "and 1/T cleavage matching the PLAU scale. Water buffered."
    )


precursor, held, piece = states = tuple(
    cell.stock(cytosol, "extracellular_prommp1_" + label, U)
    for label in ("intact", "on_plasmin", "first_piece")
)
parts: tuple[Component, ...] = (
    PlasminInitiation(enzyme=plasmin, precursor=precursor, held=held, mature=intermediate,
                      peptide=piece),
    Access(pool=plasmin).named("extracellular_plasmin_access"),
    degradation(plasmin, 0.1 / T, source="Assume free plasmin clearance like extracellular PLAU."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
