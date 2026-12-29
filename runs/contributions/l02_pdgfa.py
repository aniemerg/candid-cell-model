"""Count PDGF chain equivalents from ER pairing through secretion.

R03 P04085 rows 118122–24 (IDA, IPI with P01127) and PMID 1644262
support AA, AB and BB species. PMID 1639841, CHO short-A and B cohorts,
motivates a retained BB fraction after Golgi processing. Follow intact
chain equivalents, omitting propeptide mass, late turnover and any
receptor action. Use cytosol-indexed secretion stages as in l11_copii.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Pairing(Component):
    source = (
        "P04085. Random pairing hypothesis, correcting for unordered "
        "identical pairs. At equal unit inputs request 0.5 U/T AA and "
        "BB each and 1 U/T AB. Share each pool up to this total demand."
    )
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    aa: Stock = reads_amount(U)
    ab: Stock = reads_amount(U)
    bb: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    a_access = share(a, capacity=ceiling * a, grant=proportional)
    b_access = share(b, capacity=ceiling * b, grant=proportional)
    homo_a = cycle(rate=0.5 * association * a * a, per_cycle=[spend(2, a), form(1, aa)])
    hetero = cycle(rate=association * a * b, per_cycle=[spend(1, a), spend(1, b), form(1, ab)])
    homo_b = cycle(rate=0.5 * association * b * b, per_cycle=[spend(2, b), form(1, bb)])


class BBPartition(Component):
    source = (
        "PMID 1639841 reports a major retained and minor secreted BB "
        "product. Assume 3:1 partition with total exit 0.5/T matching "
        "l11_copii. Stop before lysosomal turnover."
    )
    golgi: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    fraction = parameter(0.25, within=(0, 1))
    limit = parameter(1 / T, nonnegative=True)
    access = share(golgi, capacity=limit * golgi, grant=proportional)
    secrete = flow(source=golgi, target=secreted, rate=transit * fraction * golgi)
    retain = flow(source=golgi, target=retained, rate=transit * (1 - fraction) * golgi)


a = cell.stock(cytosol, "er_pdgfa_short", U)
b = cell.stock(cytosol, "er_pdgfb", U)
retained = cell.stock(cytosol, "retained_pdgf_bb", U)
routes = {
    kind: tuple(cell.stock(cytosol, f"pdgf_{kind}_{stage}", U)
                for stage in ("er", "loaded", "outbound", "golgi", "secreted"))
    for kind in ("aa", "ab", "bb")
}
pairing = Pairing(a=a, b=b, aa=routes["aa"][0], ab=routes["ab"][0], bb=routes["bb"][0]).named("pdgfa_pairing")
components: list[Component] = [pairing]
for kind, (er, loaded, outbound, golgi, secreted) in routes.items():
    components.append(coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                                   arrived=golgi).named("export_pdgf_" + kind))
    if kind == "bb":
        components.append(BBPartition(golgi=golgi, retained=retained, secreted=secreted))
    else:
        # Borrow AA-like dispatch for AB. No inferred surface residence.
        components.append(coat.SurfaceDelivery(arrived=golgi, exposed=secreted).named("secrete_pdgf_" + kind))
parts: tuple[Component, ...] = tuple(components)
# Vary B with fixed A. Across all stages count A + 2 AA + AB and
# B + 2 BB + AB, including retained BB. No added chains in baseline.
start: dict[Stock, Quantity] = {s: 0 * U for route in routes.values() for s in route}
start.update({a: 0 * U, b: 0 * U, retained: 0 * U})
