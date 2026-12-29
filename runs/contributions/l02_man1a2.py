"""O60476 PMID 9592125 human Golgi alpha1,2-mannosidase IB.
Follow two protein-bound Man8B cohorts after MAN1B1. Select
accessible N-glycans and resolve three terminal mannose releases
before MGAT1, retaining cargo identity. No change in coat sorting
is inferred. Hepatocyte 65500 total copies (PMID 35579278) does
not establish cis-Golgi active sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_loop_export import eight, m5, golgi_stock, golgi_sugar
from runs.contributions import l11_lman1_aat as aat
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import synthesis, degradation


class MannosidaseIB(Component):
    source = (
        "Assume committed local rebinding across three cuts. Match "
        "MAN1A1 3 T mean processing at unit enzyme with four 0.75 T "
        "steps including capture. Buffer calcium and water."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    mannose: Stock = reads_amount(U)
    capture = parameter((4 / 3) / (U * T), nonnegative=True)
    cut = parameter((4 / 3) / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * substrate,
                 per_cycle=[move(1, substrate, held), spend(1, enzyme)])
    first = cycle(rate=cut * held, per_cycle=[move(1, held, seven), form(1, mannose)])
    second = cycle(rate=cut * seven, per_cycle=[move(1, seven, six), form(1, mannose)])
    last = cycle(rate=cut * six,
                 per_cycle=[move(1, six, product), form(1, mannose), form(1, enzyme)],
                 publish_extent=True)


active = golgi_stock("active_man1a2")
parts: tuple[Component, ...] = (
    Access(pool=active).named("man1a2_available"),
    synthesis(active, 0 * U / T, source="Optional Golgi MAN1A2 supply."),
    degradation(active, 0.05 / T, source="Borrow MAN1A1 free lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
for name, before, after in (("loop", eight, m5), ("serpina1", aat.eight, aat.five)):
    prefix = "man1a2_" + name
    held, seven, six = states = tuple(golgi_stock(prefix + s) for s in ("_m8b", "_m7", "_m6"))
    parts += (
        Access(pool=before).named(prefix + "_partition"),
        MannosidaseIB(enzyme=active, substrate=before, held=held, seven=seven, six=six,
                      product=after, mannose=golgi_sugar).named(prefix),
    )
    start.update({s: 0 * U for s in states})
# Compare MGAT1 entry with matched MAN1A1 and varied SERPINA1.
# Each held intermediate counts one enzyme and one cargo.
