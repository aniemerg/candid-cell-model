"""Count intact tRNA-Asp reaching DARS1 after a cytosolic transit.

Reactome R-HSA-6785409 places NSUN2 methylation of C48 and C49 in
the nucleus. PMID 25063673 Fig 6 compares synthetic Asp tRNAs with
and without these two marks. Borrow reduced angiogenin susceptibility
for the marked pair. Assume intermediate protection for one mark.
The optional free cytosolic RNase cohort excludes inhibited enzyme.
Do not extrapolate fragment effects to global translation.

At fixed precursor input compare equal susceptibility with graded
protection. Follow intact delivery and Asp charging. Count each
fragment pair as one lost RNA, including any carried methyl marks.
After delivery the existing free and charged stocks ignore marks.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l04_dars1 import free
from runs.contributions.l05_nsun2 import active
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AspEditing(Component):
    source = (
        "Equivalent sites with l05_nsun2 unit 1/T hazard at 4 U SAM. "
        "Assume competing 1/T export independent of methylation."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    _rate = activity * enzyme * donor
    first = cycle(rate=2 * _rate * bare, per_cycle=[move(1, bare, one), move(1, donor, spent)], publish_extent=True)
    second = cycle(rate=_rate * one, per_cycle=[move(1, one, both), move(1, donor, spent)], publish_extent=True)
    export0 = flow(source=bare, target=unmarked, rate=transit * bare)
    export1 = flow(source=one, target=single, rate=transit * one)
    export2 = flow(source=both, target=double, rate=transit * both)


def transit_route(i: int, rna: Stock) -> Component:
    class AspTransit(Component):
        source = (
            "Compare cleavage and handoff during one mean T of exposure. "
            "Assume a halving of cleavage rate per mark from 1/T at unit "
            "accessible enzyme. Equal activity removes the preference."
        )
        enzyme: Stock = reads_amount(U)
        intact: Stock = reads_amount(U)
        fragments: Stock = reads_amount(U)
        ready: Stock = reads_amount(U)
        activity = parameter((0.5 ** i) / (U * T), nonnegative=True)
        handoff = parameter(1 / T, nonnegative=True)
        cut = flow(source=intact, target=fragments, rate=activity * enzyme * intact, publish_total=True)
        deliver = flow(source=intact, target=ready, rate=handoff * intact, publish_total=True)


    return AspTransit(enzyme=ang, intact=rna, fragments=pairs, ready=free).named(f"asp_transit_{i}")


ang = cell.stock(cytosol, "active_cytosolic_angiogenin", U)
nuclear = tuple(cell.stock(nucleus, f"asp_trna_m5c_{i}", U) for i in range(3))
exported = tuple(cell.stock(cytosol, f"asp_trna_m5c_{i}", U) for i in range(3))
pairs = cell.stock(cytosol, "cleaved_asp_trna_pairs", U)
editing = AspEditing(enzyme=active, bare=nuclear[0], one=nuclear[1], both=nuclear[2],
                     donor=sam, spent=sah, unmarked=exported[0], single=exported[1], double=exported[2])
routes = tuple(transit_route(i, rna) for i, rna in enumerate(exported))
supply = synthesis(ang, 0 * U / T, source="Conditional arrival of free active cytosolic enzyme only.")
loss = degradation(ang, 0.1 / T, source="Assume 10 T mean active lifetime as for NSUN2.")
parts: tuple[Component, ...] = (editing, *routes, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *exported, ang, pairs)}
