"""P05408. How soon can an alpha-cell PC2 pulse process glicentin?

PMID 7913882 and doi:10.1152/physrev.00024.2017 motivate a 7B2
escort, Golgi furin cleavage and acidic granule activation. Count
a single cargo slot per luminal pair. Assume the cleavage products
co-sort with proPC2. Resolve the inhibitory tail and a shorter
still inhibitory product until carboxypeptidase E (CPE) processing,
following PMID 8643504. Apply the peptide result conditionally to
human granules. No cytosolic mixing or granule exocytosis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gcg import coat, enzyme
from runs.contributions.l02_mmp13 import CollagenaseThree
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EscortCut(CollagenaseThree):
    source = "Borrow pro-BGLAP furin binding and 1 T cut. Count products as one package."


class GranuleMaturation(Component):
    source = (
        "Assume one 7B2 captures one proPC2 at unit encounter rate. "
        "Borrow 2 T granule transit from proglucagon and combine with "
        "prodomain loss. Use 1 T processing at unit CPE. Water buffered."
    )
    escort: Stock = reads_amount(U)
    pro: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    leader: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    cpe: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    lysine: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    trim = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * escort * pro, per_cycle=[move(1, pro, pair), spend(1, escort)])
    mature = cycle(rate=transit * package, per_cycle=[
        move(1, package, active), form(1, leader), form(1, amino), form(1, tail),
    ], publish_extent=True)
    remove = cycle(rate=trim * cpe * short, per_cycle=[move(1, short, inactive), form(2, lysine)])


class TailInhibition(Component):
    source = (
        "Assume unit encounter, 5 T escape and 1 T internal cut. "
        "Omit additional cuts of short inhibitor. No nM to U mapping."
    )
    active: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.2 / T, nonnegative=True)
    cut = parameter(1 / T, nonnegative=True)
    inhibit = cycle(rate=capture * active * tail, per_cycle=[move(1, active, held), spend(1, tail)])
    release = cycle(rate=escape * held, per_cycle=[move(1, held, active), form(1, tail)])
    process = cycle(rate=cut * held, per_cycle=[
        move(1, held, active), form(1, short), form(1, remainder),
    ], publish_extent=True)
    rebind = cycle(rate=capture * active * short, per_cycle=[move(1, active, blocked), spend(1, short)])
    escape_short = cycle(rate=escape * blocked, per_cycle=[move(1, blocked, active), form(1, short)])


(escort, pro, pair, loaded, outbound, golgi, held, package, leader, amino, tail,
 inhibited, short, remainder, blocked, cpe, inactive, lysine) = states = tuple(
    cell.stock(cytosol, "alpha_cell_" + name, U) for name in (
        "er_scg5", "er_propc2", "er_scg5_propc2", "scg5_copii", "scg5_outbound",
        "golgi_scg5_propc2", "furin_scg5_propc2", "sorted_propc2_split_scg5",
        "granule_pc2_prodomain", "granule_scg5_amino", "granule_scg5_tail",
        "granule_pc2_tail", "granule_short_tail", "granule_tail_remainder",
        "granule_pc2_short_tail", "granule_cpe", "granule_trimmed_tail", "granule_lysine",
    )
)
parts: tuple[Component, ...] = (
    coat.Budding(cargo=pair, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("scg5_exit"),
    EscortCut(free=furin, substrate=golgi, held=held, product=package, finish=1 / T),
    GranuleMaturation(escort=escort, pro=pro, pair=pair, package=package, active=enzyme,
                      leader=leader, amino=amino, tail=tail, short=short, cpe=cpe,
                      inactive=inactive, lysine=lysine),
    TailInhibition(active=enzyme, tail=tail, held=inhibited, short=short,
                   remainder=remainder, blocked=blocked),
    Access(pool=enzyme).named("granule_pc2_access"),
    Access(pool=inhibited).named("pc2_tail_access"),
    Access(pool=short).named("short_scg5_access"),
    synthesis(cpe, 0 * U / T, source="Optional granule enzyme delivery."),
    degradation(cpe, 0.1 / T, source="Borrow PC2 granule lifetime."),
)
# Replace direct PC2 delivery with precursor, varying escort at fixed
# CPE and proglucagon. Compare glucagon and GRPP. Each leader matches
# one amino fragment. Remainder = short + blocked + inactive. Include
# inhibited and blocked in mature PC2, with free loss in l02_gcg.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
