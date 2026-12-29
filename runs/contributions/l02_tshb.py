"""R-HSA-378952. Does common alpha supply limit thyrotropin release?

PMID 7215288 supports the TSH heterodimer. Use folded CGA and TSHB
inputs in a thyrotrope pulse with LH and FSH beta inputs withheld.
Use output separately as a thyroid epithelial TSHR input, as in
l02_fshr. No autocrine signal or endocrine travel time inferred.
doi:10.1038/s41586-022-05173-3 supports receptor engagement but
does not set affinity or relative potency against thyrostimulin.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_gphb5 import TSHRSignal, surface, gs, partner, gtp, gdp
from runs.contributions.l09_cga import route
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TSHRelease(Component):
    source = (
        "Assume 2 T delivery of fully glycosylated TSH from Golgi "
        "and 1 T release of a secretion-ready granule cohort under "
        "permissive stimulation. Track hormone dimers, not vesicles."
    )
    arrived: Stock = reads_amount(U)
    granule: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    sorting = parameter(0.5 / T, nonnegative=True)
    fusion = parameter(1 / T, nonnegative=True)
    pack = flow(source=arrived, target=granule, rate=sorting * arrived)
    secrete = flow(source=granule, target=released, rate=fusion * granule, publish_total=True)


assembly, states = route("tsh")
granule, outside, held = tuple(cell.stock(cytosol, name, U) for name in (
    "releasable_granule_tsh", "outside_tsh", "surface_tsh_tshr",
))
parts: tuple[Component, ...] = (
    *assembly,
    TSHRelease(arrived=states[-1], granule=granule, released=outside),
    TSHRSignal(peptide=outside, receptor=surface, bound=held, trimer=gs.trimer,
               active=gs.active, partner=partner, gtp=gtp, gdp=gdp).named("thyrotropin_gs"),
)
# Compare secreted dimers across CGA supply. In recipient compare Gs
# release and thyrostimulin occupancy. All stages after free TSHB
# contain one alpha and one beta. Held additionally counts one TSHR.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, granule, outside, held)}
