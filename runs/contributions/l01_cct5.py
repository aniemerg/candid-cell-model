"""A finite CCT5 supply can expand the shared TRiC folding capacity.

At equal late-subunit input and ACTB and tubulin demand, compare CCT
occupancy and l12_tubulin_cct hydrolysis with and without extra CCT5.
Each completed double ring yields two modeled client slots. Count one
CCT5 per slot, including all occupied states. For this pulse supply
ADP-preloaded subunits, eight ADP equivalents per assembled slot, and
leave nucleotide exchange and ATP hydrolysis on the existing clients.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_folding import cct
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChaperoninAssembly(Component):
    source = (
        "P48643. PMID 37625406 supports early CCT2/4/5/7 association "
        "and labile late subunits. Use matched input sets for CCT2/4/7 "
        "and CCT3/6. P17987 is TCP1 (CCT1). Assume CCT8 joins before "
        "TCP1 and CCT3/6, without requiring this unique order in cells. "
        "Count individual ring equivalents during concurrent assembly "
        "and pair only for release as usable slots. Assume comparable "
        "1 T assembly stages at unit partners, no allosteric coupling, "
        "stable completed complexes and 2/T precursor access limits."
    )
    five: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    eight: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    tcp1: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    five_access = share(five, capacity=ceiling * five, grant=proportional)
    late_access = share(late, capacity=ceiling * late, grant=proportional)
    tcp1_access = share(tcp1, capacity=ceiling * tcp1, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    closure = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    stabilize = cycle(rate=capture * five * early,
                      per_cycle=[spend(1, five), move(1, early, core)])
    extend = cycle(rate=capture * core * eight,
                   per_cycle=[spend(1, eight), move(1, core, extended)])
    recruit = cycle(rate=capture * extended * tcp1,
                    per_cycle=[spend(1, tcp1), move(1, extended, joined)], publish_extent=True)
    close = cycle(rate=closure * joined * late,
                  per_cycle=[spend(1, late), move(1, joined, ring)])
    pair = cycle(rate=pairing * ring * ring / 2,
                 per_cycle=[move(2, ring, slots)], publish_extent=True)


five, early, core, late, ring = (
    cell.stock(cytosol, name, U) for name in (
        "free_cct5", "cct2_4_7_sets", "cct2_4_5_7_intermediate",
        "cct3_6_sets", "complete_cct_ring",
    )
)
# Compare tubulin transfer at equal CCT8 and declining TCP1 supply.
# Include joined and ring plus mature slots in the TCP1 total.
eight = cell.stock(cytosol, "available_cct8", U)
extended = cell.stock(cytosol, "cct2_4_5_7_8", U)
tcp1 = cell.stock(cytosol, "available_tcp1", U)
joined = cell.stock(cytosol, "tcp1_cct2_4_5_7_8", U)
route = ChaperoninAssembly(five=five, early=early, core=core, eight=eight, extended=extended,
                           tcp1=tcp1, joined=joined, late=late, ring=ring, slots=cct)
parts: tuple[Component, ...] = (
    route,
    synthesis(five, 0 * U / T, source="Optional CCT5 input pulse."),
    degradation(five, 0.05 / T, source="Assume free CCT5 persists for 20 T on average."),
    degradation(late, 0.5 / T, source="Assume 2 T mean late-set availability before loss."),
    synthesis(tcp1, 0 * U / T, source="Optional TCP1 pulse as for CCT5."),
    degradation(tcp1, 0.5 / T, source="Assume labile free TCP1 matches late-set lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (five, early, core, eight, extended, tcp1, joined, late, ring)}
