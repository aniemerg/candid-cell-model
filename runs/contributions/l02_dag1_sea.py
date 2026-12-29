"""R-HSA-9913329, PMID 17905726 ER SEA autoproteolysis.
Supply an additional muscle DAG1 cohort. Select molecules receiving
one representative M3-eligible O-mannose before self-cleavage. The
two subunits remain noncovalently associated. Count one pair as one
modified site entering POMGNT2. This ordering is illustrative and
does not require cleavage for all glycosylation or ligand binding.

Use the existing POMT1:POMT2 activity and Dol-P-Man allocation.
Each pair costs one donor and returns one carrier. Compare GPI Man3
and downstream matriglycan production at fixed donor. This increment
does not also enter the generic bare site stock or brain M2 route.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l12_pigb import MannoseTransfer, donor, modified, pomt
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DystroglycanSelfCleavage(Component):
    source = (
        "PMID 17905726. Intramolecular cleavage requires no free "
        "protease. Assume a 1 T mean delay including local folding, "
        "buffered water and no subunit separation during ER processing."
    )
    precursor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    split = flow(source=precursor, target=pair, rate=rate * precursor, publish_total=True)


bare = cell.stock(cytosol, "er_dag1_m3_precursor", U)
primed = cell.stock(cytosol, "er_dag1_oman_uncleaved", U)
parts: tuple[Component, ...] = (
    MannoseTransfer(active=pomt, donor=donor, carrier=dol_p, target_site=bare,
                    product=primed).named("dag1_m3_priming"),
    DystroglycanSelfCleavage(precursor=primed, pair=modified),
)
start: dict[Stock, Quantity] = {bare: 0 * U, primed: 0 * U}
