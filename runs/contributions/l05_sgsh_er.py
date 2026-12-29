"""PMID 24816101, human sulfamidase structure with catalytic
formylglycine. Follow one conditional SGSH precursor pulse from ER
through existing lysosomal activity. Substitute this input for the
matching portion of effective delivery in l09_sgsh. Keep loss there.
At equal precursor compare SUMF2 occupancy, sulfate release and
acetyl donor use by HGSNAT. Count sulfur equivalents from activation
separately from sulfate released during lysosomal catalysis.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l11_sumf1 as fge
from runs.contributions.l06_arsa_er import ArsaArrival
from runs.contributions.l09_sgsh import sgsh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SgshActivation(fge.SulfataseActivation):
    source = (
        "Q8NBK3 RHEA:51152. Assume SGSH has the ARSI 1 U midpoint "
        "and 1/T maximum per enzyme at unit oxygen and 2 U GSH. "
        "Independent dilute precursors compete for shared reducing "
        "equivalents. Only free copper-loaded SUMF1 participates."
    )


class SgshArrival(ArsaArrival):
    source = "Assume permissive Golgi sorting and metal loading over the ARSA 1 T delay."


precursor = cell.stock(cytosol, "er_unmodified_sgsh", U)
ready = cell.stock(cytosol, "er_formylglycine_sgsh", U)
parts: tuple[Component, ...] = (
    SgshActivation(enzyme=fge.enzyme, precursor=precursor, mature=ready, reduced=fge.gsh,
                   oxidized=fge.gssg, oxygen=fge.oxygen, sulfide=fge.sulfur),
    SgshArrival(ready=ready, delivered=sgsh),
)
start: dict[Stock, Quantity] = {precursor: 0 * U, ready: 0 * U}
