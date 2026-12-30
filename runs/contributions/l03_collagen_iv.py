"""A pulse of alpha3/4/5 collagen IV through shared ER export.

Track each chain before assembly, protomers after it and pairs at the
NC1 junction. ER, Golgi and extracellular stages are labels in the
existing cargo bookkeeping. U and T are illustrative. Empty alpha5
specifies a withheld input, supply 1 U to match both other chains.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter,
    reads_amount, spend,
)
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CollagenIVAssembly(Component):
    source = (
        "CPX-1725 Identifiers (ECO:0005547, inferred), one Q01955, P53420 "
        "and P29400. Pool selection and folding into net association of "
        "mature chains. Assume one protomer U/T at unit chain supplies."
    )
    a3: Stock = reads_amount(U)
    a4: Stock = reads_amount(U)
    a5: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(
        rate=association * a3 * a4 * a5,
        per_cycle=[spend(1, a3), spend(1, a4), spend(1, a5), form(1, trimer)],
        publish_extent=True,
    )


# PMID 32554938 supports COPII involvement. Extrapolate to alpha345 and use
# the common l11_copii slots and ceiling for all competing cargo.


class NC1Junction(Component):
    source = (
        "CPX-1725 Complex properties, two secreted protomers pair via NC1. "
        "Ignore covalent stabilization and larger 7S networks. Borrow 0.5/T "
        "from SurfaceDelivery for dispatch and match the initial fractional "
        "pairing loss at unit extracellular abundance."
    )
    golgi: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    association = parameter(0.25 / (U * T), nonnegative=True)
    secrete = flow(source=golgi, target=secreted, rate=transit * golgi, publish_total=True)
    join = cycle(rate=association * secreted * secreted,
                 per_cycle=[spend(2, secreted), form(1, paired)])


def collagen(stage: str) -> Stock:
    return cell.stock(cytosol, "collagen_iv_" + stage, U)


a3, a4, a5 = (collagen(chain) for chain in ("er_alpha3", "er_alpha4", "er_alpha5"))
trimer = collagen("er_345")
loaded = collagen("copii_345")
outbound = collagen("outbound_345")
golgi = collagen("golgi_345")
secreted = collagen("secreted_345")
paired = collagen("nc1_pairs_345")
assembly = CollagenIVAssembly(a3=a3, a4=a4, a5=a5, trimer=trimer)
transport = coat.Budding(cargo=trimer, capacity=coat.free, loaded=loaded,
                         outbound=outbound, arrived=golgi).named("collagen_iv_export")
junction = NC1Junction(golgi=golgi, secreted=secreted, paired=paired)
parts: tuple[Component, ...] = (assembly, transport, junction)
start: dict[Stock, Quantity] = {
    a3: 1 * U, a4: 1 * U, a5: 0 * U, trimer: 0 * U, loaded: 0 * U,
    outbound: 0 * U, golgi: 0 * U, secreted: 0 * U, paired: 0 * U,
}
