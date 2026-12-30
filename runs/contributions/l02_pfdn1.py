"""O60925. Resolve the final PFDN1 requirement of canonical prefoldin.

JBC 279:4196–4203 reconstituted functional prefoldin from six
subunits. doi:10.1186/s13578-020-00446-8 describes 2:3 and 5:6
subassemblies, completed by 1 and 4. Approximate the latter as
concerted. Draw from individual PFDN2/6 before set allocation.
Do not also preload canonical partner sets for these same chains.
The common product serves both tubulin and actin binding.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_folding import pfd
from runs.contributions.l02_pfdn2 import two, six
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CanonicalPrefoldin(Component):
    source = (
        "Borrow l02_paq unit encounter coefficients, group dimer "
        "joining before closure, and hold intermediates together "
        "over the short assembly pulse. No affinity ranking."
    )
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    joining = parameter(1 / (U * T), nonnegative=True)
    closure = parameter(1 / (U * U * T), nonnegative=True)
    first = cycle(rate=pairing * two * three, per_cycle=[spend(1, two), spend(1, three), form(1, left)])
    second = cycle(rate=pairing * five * six, per_cycle=[spend(1, five), spend(1, six), form(1, right)])
    join = cycle(rate=joining * left * right, per_cycle=[spend(1, left), spend(1, right), form(1, core)])
    finish = cycle(rate=closure * one * four * core,
                   per_cycle=[spend(1, one), spend(1, four), spend(1, core), form(1, product)],
                   publish_extent=True)


one, three, four, five, left, right, core = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_pfdn1", "free_vbp1", "free_pfdn4", "free_pfdn5", "pfdn2_vbp1", "pfdn5_pfdn6", "pfdn2356",
))
parts: tuple[Component, ...] = (
    CanonicalPrefoldin(one=one, two=two, three=three, four=four, five=five, six=six,
                       left=left, right=right, core=core, product=pfd),
)
# Compare CCT handoff and PAQ supply across PFDN1 inputs. Core
# can retain 2 and 6 even when closure stalls. Without translation or loss, one plus closure
# extent is conserved, as is four plus closure extent.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=core).named("bl_l02_pfdn1_core_access"),
    SharedDemand(pool=one).named("bl_l02_pfdn1_one_access"),
)
