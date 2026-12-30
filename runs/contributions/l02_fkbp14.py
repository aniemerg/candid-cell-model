"""A type III procollagen cohort competes with type I for COPII.

Q9NWM8 RHEA:16237, PMID 24821723 Table 3. Initial optical refolding
slopes for the 4-hydroxylated type III quarter fragment were 52.8
without vs 60.8 with FKBP22 (10^-4 millidegrees/s). Transfer only
the ratio at a nominal 1 U active FKBP14. Count one preassociated
trimer with one representative cis prolyl bond. Triple helix capture
traps trans. Apply the same multiplier both ways before trapping.
No inference of yield or extrapolation to type I proline sites.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter,
    proportional, reads_amount, share,
)
from runs.contributions.l01_pcolce2 import bmp1
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TypeThreeRefolding(Component):
    source = (
        "Assume spontaneous forward rate 1/T like type I readiness, "
        "4:1 trans preference and 1 T helix locking. Use linear "
        "catalyst response near the comparison. Share trans access "
        "above both unit demands. Borrow type I 2 T Golgi transit "
        "and basal C cleavage by BMP1 (P13497, PMID 31152061)."
    )
    enzyme: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    spontaneous = parameter(1 / T, nonnegative=True)
    addition = parameter((60.8 / 52.8 - 1) / (U * T), nonnegative=True)
    reverse_ratio = parameter(0.25, nonnegative=True)
    lock = parameter(1 / T, nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(trans, capacity=limit * trans, grant=proportional)
    _rate = spontaneous + addition * enzyme
    forward = flow(source=cis, target=trans, rate=_rate * cis)
    reverse = flow(source=trans, target=cis, rate=reverse_ratio * _rate * trans)
    trap = flow(source=trans, target=folded, rate=lock * trans, publish_total=True)
    secrete = flow(source=golgi, target=secreted, rate=transit * golgi)
    cut = cycle(rate=activity * protease * secreted,
                per_cycle=[move(1, secreted, cleaved), form(1, fragment)], publish_extent=True)


active = cell.stock(cytosol, "er_luminal_fkbp14", U)
cis, trans, folded, loaded, outbound, golgi, secreted, cleaved, fragment = stages = tuple(
    cell.stock(cytosol, "procollagen_iii_" + stage, U)
    for stage in ("er_cis", "er_trans", "er_folded", "loaded", "outbound",
                  "golgi", "secreted", "c_cleaved", "c_propeptide")
)
route = TypeThreeRefolding(enzyme=active, cis=cis, trans=trans, folded=folded, golgi=golgi,
                           secreted=secreted, protease=bmp1, cleaved=cleaved, fragment=fragment)
transport = Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
                    arrived=golgi).named("procollagen_iii_export")
parts: tuple[Component, ...] = (
    route, transport,
    synthesis(active, 0.1 * U / T, source="Assume balanced ER supply at 1 U."),
    degradation(active, 0.1 / T, source="Borrow FKBP65 illustrative 10 T lifetime."),
)
# At equal cis and type I inputs vary active FKBP14 and compare early
# type I export. Sum stages excluding fragment to recover trimer input.
start: dict[Stock, Quantity] = {active: 1 * U, **{s: 0 * U for s in stages}}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_fkbp14 = measured_lifetime("FKBP14", active)
parts = life_fkbp14.renew(parts)
start.update(life_fkbp14.start)
