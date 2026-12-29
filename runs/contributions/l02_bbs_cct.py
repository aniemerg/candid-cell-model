"""PMID 20080638 Table S1 found CCT1/2/3/4/5/8 with BBS6,
BBS12 and BBS7. Select one unit of each to build the reserved
l12_bbs10 set. Use the existing CCT2:4 pair before incorporation
into the TRiC early hemisphere. Subsequent grouping is bookkeeping,
not a claim of stable intermediates or canonical ring arrangement.
PMID 22500027 motivates the existing transient BBS10 pathway.

Replace reserved sets with BBS6 and BBS12 at matched CCT subunit
inputs. Compare BBS7 loss, BBS2 capture and CCT capacity for ACTB.
Count one CCT2 and CCT4 from pair capture through completed,
BBS10-occupied and BBS7-occupied forms. These factors return intact
after BBS2 handoff. Do not consume a second intact CCT ring.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cct4 import right
from runs.contributions.l01_cct5 import tcp1, three, five, eight
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_bbs10 import factors
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BbsCctLoading(Component):
    source = (
        "Assume one unit encounter/T and 2 T mean escape for "
        "partial sets as for BBS10 visits. Completed sets remain "
        "committed during the pulse. Nucleotide preloading implicit."
    )
    six: Stock = reads_amount(U)
    twelve: Stock = reads_amount(U)
    two_four: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    eight: Stock = reads_amount(U)
    seed: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=capture * six * twelve * two_four,
                    per_cycle=[move(1, two_four, seed), spend(1, six), spend(1, twelve)])
    abort = cycle(rate=release * seed,
                  per_cycle=[move(1, seed, two_four), form(1, six), form(1, twelve)])
    extend = cycle(rate=capture * seed * five * eight,
                   per_cycle=[move(1, seed, partial), spend(1, five), spend(1, eight)])
    reverse = cycle(rate=release * partial,
                    per_cycle=[move(1, partial, seed), form(1, five), form(1, eight)])
    finish = cycle(rate=capture * partial * one * three,
                   per_cycle=[move(1, partial, complete), spend(1, one), spend(1, three)],
                   publish_extent=True)


six, twelve, seed, partial = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_bbs6", "available_bbs12", "bbs6_bbs12_cct24", "bbs6_bbs12_cct2458",
))
parts: tuple[Component, ...] = (
    BbsCctLoading(six=six, twelve=twelve, two_four=right, one=tcp1, three=three, five=five,
                  eight=eight, seed=seed, partial=partial, complete=factors),
    Access(pool=right).named("cct24_bbs_choice"),
    Access(pool=seed).named("bbs_cct_seed_access"),
    Access(pool=partial).named("bbs_cct_partial_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
