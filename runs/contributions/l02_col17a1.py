"""R-HSA-8944225. Keratinocyte ADAM shedding PMID 12356719 and
laminin-332-dependent ectodomain deposition PMID 21801871. Track
only ADAM10-mediated release. Count a trimer after three effective
cuts. Ignore intermediate cleavage states and membrane stub removal.

Assume one available laminin per retained ectodomain and no further
recruitment of deposited complexes in the pulse. This tests short-term
availability for collagen VII anchoring without implying overlapping
binding sites. Count three membrane remnants per free or retained
ectodomain. Borrow a 1 T cut at unit enzyme from CDH1 and 10 T
residence from the existing laminin-332 anchoring model.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l02_laminin332 import secreted
from runs.contributions.l05_mir449 import adam10
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeXVIITrimer(ProcollagenHomotrimer):
    source = "R-HSA-8944225. Assume type III assembly scale 1 U/T at 3 U inserted chains."


class TypeXVIIDeposition(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    laminin: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    activity = parameter((1 / 3) / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    shed = cycle(rate=activity * enzyme * intact,
                 per_cycle=[move(1, intact, soluble), form(3, stub)], publish_extent=True)
    retain = cycle(rate=capture * laminin * soluble,
                   per_cycle=[move(1, soluble, deposited), spend(1, laminin)], publish_extent=True)
    release = cycle(rate=off * deposited, per_cycle=[move(1, deposited, soluble), form(1, laminin)])


chain, folded, loaded, outbound, golgi, surface, stub, shed, retained = states = tuple(
    cell.stock(cytosol, "col17a1_" + label, U)
    for label in ("er_chain", "er_trimer", "loaded", "outbound", "golgi", "surface",
                  "membrane_stub", "ectodomain", "on_laminin332")
)
parts: tuple[Component, ...] = (
    TypeXVIITrimer(chain=chain, trimer=folded),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_xvii_export"),
    SurfaceDelivery(arrived=golgi, exposed=surface).named("type_xvii_display"),
    TypeXVIIDeposition(enzyme=adam10, intact=surface, stub=stub, soluble=shed,
                       laminin=secreted, deposited=retained),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
