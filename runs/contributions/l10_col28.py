"""Optional collagen XXVIII secretion competes with collagen IV for coat.

R03 CPX-1769 roster Q2UY09(3) is inferred (ECO:0005547). Mouse UniProt
Q2UY11 subunit field reports secreted homotrimer under nonreducing
conditions. Borrow the assembly state for human Q2UY09 as in its UniProt
annotation by similarity. Do not infer a number of functional adhesion sites.

Compare the same collagen IV pulse with and without three extra COL28A1
chain units. Follow COPII capture of the other trimer. Include loaded in
coat totals. Free chains plus three times all trimer states is conserved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CollagenXXVIII(Component):
    source = (
        "CPX-1769 homotrimer. Assume preprocessed chains and rapid association "
        "after a folding delay of 2 T per chain equivalent. Use the existing "
        "collagen IV COPII allocation by analogy (PMID 32554938, human "
        "alpha1(IV) trafficking), then the same synthetic Golgi transit time."
    )
    chain: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    folding = parameter(0.5 / T, nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(
        rate=folding * chain / 3, per_cycle=[spend(3, chain), form(1, trimer)], publish_extent=True,
    )
    secrete = flow(source=golgi, target=released, rate=transit * golgi, publish_total=True)


chain, trimer, loaded, outbound, golgi, released = (
    cell.stock(cytosol, "collagen_xxviii_" + stage, U)
    for stage in ("er_chain", "er_trimer", "copii", "outbound", "golgi", "secreted")
)
processing = CollagenXXVIII(chain=chain, trimer=trimer, golgi=golgi, released=released)
transport = coat.Budding(
    cargo=trimer, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi,
).named("collagen_xxviii_export")
parts: tuple[Component, ...] = (processing, transport)
# No added chain pulse by default. No ongoing synthesis or disposal in the closed cohort.
start: dict[Stock, Quantity] = {x: 0 * U for x in (chain, trimer, loaded, outbound, golgi, released)}
