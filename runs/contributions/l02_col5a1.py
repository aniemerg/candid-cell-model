"""R-HSA-8944223. PMID 11741999 recombinant type V heterotrimers.
Select two pro-alpha1(V) and one pro-alpha2(V). Track only BMP1
N-terminal processing of the two alpha1 chains. C-terminal processing
and subsequent fiber incorporation unresolved. Follow ER assembly
and shared COPII through secretion to an occupied BMP1 intermediate.

Assume type I assembly scale 1 U/T at 2 and 1 U, 2 T secretion,
1/(U T) capture and 1 T per cut with processive retention of BMP1.
One occupied trimer withholds one BMP1 from pro-LOX activation.
Each completion releases two N fragments and restores that BMP1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pcolce2 import bmp1
from runs.contributions.l12_col11 import v as a2
from cellmodel import proportional, share
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeVProcessing(Component):
    source = __doc__
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    cut: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    # Compete with the V/XI hybrid at an assumed two COL5A2 pools per T.
    limit = parameter(2 / T, nonnegative=True)
    access = share(second, capacity=limit * second, grant=proportional)
    association = parameter(0.25 / (U * U * T), nonnegative=True)
    delivery = parameter(0.5 / T, nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    processing = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=association * first * first * second,
                     per_cycle=[spend(2, first), spend(1, second), form(1, trimer)], publish_extent=True)
    secrete = flow(source=golgi, target=secreted, rate=delivery * golgi)
    bind = cycle(rate=encounter * protease * secreted,
                 per_cycle=[move(1, secreted, held), spend(1, protease)])
    release = cycle(rate=processing * held,
                    per_cycle=[move(1, held, cut), form(1, protease), form(2, fragment)], publish_extent=True)


a1, folded, loaded, outbound, golgi, secreted, held, cut, fragment = states = tuple(
    cell.stock(cytosol, "procollagen_v_" + label, U)
    for label in ("er_alpha1", "er_trimer", "loaded", "outbound", "golgi",
                  "secreted", "bmp1_bound", "n_processed", "alpha1_n_fragment")
)
parts: tuple[Component, ...] = (
    TypeVProcessing(first=a1, second=a2, trimer=folded, golgi=golgi, secreted=secreted,
                    protease=bmp1, held=held, cut=cut, fragment=fragment),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_v_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
