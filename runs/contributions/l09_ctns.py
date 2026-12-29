"""CTNS isoform 1 feeds the same cytosolic cystine as apical rBAT.

O60931 row 62134, RHEA:66172. One lumenal proton travels with each
cystine, returning through the shared lysosomal pump. PMID 22232659
reports apparent Km 75 µM at pH 5.0. Keep the 278 µM result (PMID
11689434) separate. Assume a local 300 µM/U cystine scale to place
the acidic half response at a quarter-unit pulse. The proton stock
counts exchangeable equivalents and does not define pH. Ignore reverse
transport during this pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_txnrd1 import ThioredoxinReduction, dimer, nadph, nadp
from runs.contributions.l06_cth import cysteine
from runs.contributions.l08_zinc import lysosome, acid, displaced
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rbat import inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CystineExport(Component):
    source = (
        "Assume independent cystine saturation and low-load proton access. "
        "At 2 U acid and unit carrier match the ZnT 1/T depletion scale "
        "for 0.25 U lumen substrate."
    )
    carrier: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    proton: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    half = parameter(0.25 * U)
    turnover = parameter(0.25 / (U * T), nonnegative=True)
    export = cycle(rate=turnover * carrier * proton * lumen / (half + lumen),
                   per_cycle=[move(1, lumen, exported), move(1, proton, displaced)],
                   publish_extent=True)


class Trp14Turnover(Component):
    source = (
        "PMID 38811853 supports TRP14-mediated intracellular cystine "
        "reduction in human cells. Assume a 1 T reaction at unit reduced "
        "protein, recycling through TXNRD1 at the shared thioredoxin scale."
    )
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reduce = cycle(rate=activity * reduced * substrate,
                   per_cycle=[move(1, reduced, oxidized), spend(1, substrate), form(2, product)],
                   publish_extent=True)


carrier = cell.stock(lysosome, "active_ctns_isoform_1", U)
lumen = cell.stock(lysosome, "cystine", U)
reduced = cell.stock(cytosol, "trp14_reduced", U)
oxidized = cell.stock(cytosol, "trp14_oxidized", U)
entry = CystineExport(carrier=carrier, lumen=lumen, exported=inside, proton=acid, displaced=displaced)
conversion = Trp14Turnover(reduced=reduced, oxidized=oxidized, substrate=inside, product=cysteine)
restore = ThioredoxinReduction(enzyme=dimer, oxidized=oxidized, reduced=reduced,
                               nadph=nadph, nadp=nadp).named("trp14_reduction")
parts: tuple[Component, ...] = (
    entry, conversion, restore, Access(pool=reduced).named("trp14_access"),
    *(rule for enzyme in (carrier, reduced) for rule in (
        synthesis(enzyme, 0.1 * U / T, source="Assume replacement at one unit free."),
        degradation(enzyme, 0.1 / T, source="Borrow CTH lifetime. Ignore loss during recycling."),
    )),
)
# Optional lumenal pulse. Count two cysteine equivalents per cystine
# and compare gamma-glutamylcysteine formation and NADPH demand.
start: dict[Stock, Quantity] = {carrier: 1 * U, lumen: 0 * U, reduced: 1 * U, oxidized: 0 * U}
