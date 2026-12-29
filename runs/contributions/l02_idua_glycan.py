"""PMID 23959878, human IDUA structural and enzymatic work.
A mannose on the Asn372 N-glycan contacts substrate. Select the
high-mannose competent cohort. Replace an equal portion of the
initial mature IDUA pulse by ER chains with this site exposed.
Do not duplicate l09_ids basal synthesis or retirement. Other
glycans and sorting signals assumed adequate. No assertion that
the unmodified form has zero residual activity in vitro.

At matched IDS vary lipid donor and compare lysosomal iduronate release and SGSH input. Include bound IDUA
in the protein total. One donor per added enzyme, with one
PP-dolichol released. Only lysosomal cargo can capture HS ends.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_shh_glycan import HedgehogSite, donor, carrier, active
from runs.contributions.l09_ids import idua
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IduaSite(HedgehogSite):
    source = "Assume OST-A capture and transfer at CDH1 rates of 1/(U T) for this site."


class IduaDelivery(Component):
    source = "Assume 2 T Golgi sorting, trimming and lysosomal delivery with unit recovery."
    cargo: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    delivery = parameter(0.5 / T, nonnegative=True)
    arrive = flow(source=cargo, target=enzyme, rate=delivery * cargo, publish_total=True)


chain, bound, marked, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, "idua_" + label, U)
    for label in ("er_exposed", "ost_a", "er_glycosylated", "loaded", "outbound", "golgi")
)
parts: tuple[Component, ...] = (
    IduaSite(chain=chain, enzyme=active, engaged=bound, lipid=donor, spent=carrier, product=marked),
    Budding(cargo=marked, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("idua_export"),
    IduaDelivery(cargo=golgi, enzyme=idua),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
