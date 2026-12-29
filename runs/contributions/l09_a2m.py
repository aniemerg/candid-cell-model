"""R-HSA-1454781. PMID 2470748 found slower human stromelysin
than collagenase capture by human alpha2-macroglobulin. Use the
ordering only. LRP1 clearance of alpha2M complexes (background in
PMID 18648652) shares the receptor used by hemopexin. Compare
mobile FN cleavage and heme uptake with finite extracellular A2M.
Hepatocyte totals and half-lives cannot set plasma tetramer supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_mmp1 import active as one
from runs.contributions.l09_mmp3 import active as three
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_a1m import receptor, lysosome
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MacroglobulinCapture(Component):
    source = (
        "Assume one bulky protease trapped per tetramer at dilute "
        "loading. Lump bait cleavage with irreversible loss of access "
        "to matrix proteins. Assume MMP1 capture 1/T at unit trap, "
        "MMP3 half that. Borrow LRP1 uptake 0.5/(U T), allowing "
        "one T of receptor occupancy before surface return."
    )
    trap: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    caught: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    uptake = parameter(0.5 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    enclose = cycle(rate=binding * trap * enzyme,
                    per_cycle=[move(1, enzyme, caught), spend(1, trap)])
    bind = cycle(rate=uptake * caught * receptor,
                 per_cycle=[move(1, caught, engaged), spend(1, receptor)])
    deliver = cycle(rate=delivery * engaged,
                    per_cycle=[move(1, engaged, retired), form(1, receptor)],
                    publish_extent=True)


trap = cell.stock(cytosol, "external_a2m_tetramer", U)
parts: tuple[Component, ...] = (
    Access(pool=trap).named("a2m_access"),
    Access(pool=receptor).named("surface_lrp1_access"),
)
start: dict[Stock, Quantity] = {trap: 0 * U}
for label, enzyme, k in (("mmp1", one, 1), ("mmp3", three, 0.5)):
    caught = cell.stock(cytosol, "a2m_trapped_" + label, U)
    engaged = cell.stock(cytosol, "lrp1_a2m_" + label, U)
    retired = cell.stock(lysosome, "retired_a2m_" + label, U)
    parts += (MacroglobulinCapture(trap=trap, enzyme=enzyme, caught=caught, receptor=receptor,
                                  engaged=engaged, retired=retired,
                                  binding=k / (U * T)).named("a2m_" + label),)
    # Each form retains one tetramer and one protease equivalent.
    start.update({s: 0 * U for s in (caught, engaged, retired)})
