"""A5PLN9. TRAPPC13 completes the TRAPPIII cohort that Sedlin and TRAPPC8 finish.

GO:1990072. PMID 28536105 (human cells): TRAPPC13 depletion lowers
Rab1a and Rab1b activity and impairs autophagy. PMID 34229011
(purified complexes): TRAPPIII, with TRAPPC13 among its specific
subunits, exchanges nucleotide on Rab1 and Rab43 and on none of 18
other Rabs tested, faster on membranes.

l11_trappiii starts from a cohort that already holds TRAPPC13. Here
the subunit is its own stock. One free TRAPPC13 joins one cohort
lacking it, and the product is l11_trappiii.partial. Sedlin and
TRAPPC8 docking, Rab1B GDP release and GTP capture at the early
Golgi, GBF1 recruitment and the l09_tbc1d14 ATG9A return then follow
from existing code. TRAPPII and Rab1B renewal still load Rab1B, so
withholding TRAPPC13 lowers Rab1B-GTP without removing it, as in the
depletion result. Compare Rab1B-GTP, GBF1 loading and ATG9A return
across TRAPPC13 supply at fixed cohort, Sedlin and TRAPPC8.

Limiting case: a cohort without TRAPPC13 goes no further. Its
position and assembly order are not resolved here. Rab43 has no
stock and is left out. Each completed state downstream counts one
TRAPPC13. Implemented without execution, illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_trappiii import partial
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrappThirteenIncorporation(Component):
    source = (
        "PMID 28536105 and 34229011 give membership and the Rab1 "
        "consequence, no rate. Assumed: one TRAPPC13 per complex, "
        "the 1/(U T) encounter of the Sedlin and TRAPPC8 steps, and "
        "stable incorporation. Release is left out so a directly "
        "supplied partial cohort does not shed a subunit."
    )
    subunit: Stock = reads_amount(U)
    cohort: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=joining * subunit * cohort,
                 per_cycle=[spend(1, subunit), spend(1, cohort), form(1, complete)],
                 publish_extent=True)


c13 = cell.stock(cytosol, "free_trappc13", U)
lacking = cell.stock(cytosol, "trappiii_without_trappc2_c8_c13", U)
# partial keeps its supply, loss and policy in l11_trappiii. Joining
# and loss draw on each new pool together.
parts: tuple[Component, ...] = (
    TrappThirteenIncorporation(subunit=c13, cohort=lacking, complete=partial).named(
        "l08b_trappc13_incorporation"),
    *(component for pool, label in ((c13, "trappc13"), (lacking, "trappiii_without_c13"))
      for component in (
          synthesis(pool, 0 * U / T, source="Optional pulse of available assembly partners."),
          degradation(pool, 0.05 / T, source="Borrow free TRAPPIII loss for unassembled forms."),
          Access(pool=pool).named("l08b_access_" + label),
      )),
)
start: dict[Stock, Quantity] = {c13: 0 * U, lacking: 0 * U}


# TRAPPC13 (UniProt A5PLN9, GO:1990072) supplies the cytosol pool read by
# TrappThirteenIncorporation.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "TRAPPC13", c13, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
