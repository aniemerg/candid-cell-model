"""PMID 24811713, human eIF2B alpha homodimer in biophysical assays.
PMID 24532666 supports the two-copy subunit stoichiometry used by
l05_eif2b2. Resolve free alpha from an optional message pulse. Count
two chains in each free dimer and each new assembled decamer, including
inhibited complexes. Existing decamer loss removes both. No exchange
assigned to alpha alone. Compare beta tetramer retention and eIF2
reloading as alpha supply rises at fixed other subunits.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l05_eif2b2 import alpha_pair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class AlphaDimer(Component):
    source = (
        "Assume reversible dimer formation with beta recruitment scale "
        "per pair, combinatorial factor absorbed, and 10 T residence "
        "favoring dimers at unit input. No cellular affinity inferred."
    )
    monomer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    pair = cycle(rate=binding * monomer * monomer,
                 per_cycle=[spend(2, monomer), form(1, dimer)], publish_extent=True)
    split = cycle(rate=off * dimer, per_cycle=[spend(1, dimer), form(2, monomer)])


message, inactive, engaged, alpha = (cell.stock(cytosol, key, U) for key in (
    "eif2b1_message", "eif2b1_short_tail", "eif2b1_engaged", "free_eif2b1",
))
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=alpha).named("translate_eif2b1"),
    tr.MessageDecay(message=message, inactive=inactive).named("eif2b1_decay"),
    AlphaDimer(monomer=alpha, dimer=alpha_pair),
    Access(pool=alpha).named("eif2b1_access"),
    Access(pool=alpha_pair).named("eif2b_alpha_dimer_access"),
    degradation(alpha, 0.1 / T, source="Match unassembled epsilon loss. Protect dimerized subunits."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, engaged, alpha)}
