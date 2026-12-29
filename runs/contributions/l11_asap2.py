"""Compare ARF5-dependent integrin uptake at equal IQSEC1 and
varying ARF6. Sum GDP and GTP forms separately for each ARF.
One Pi per reset. Existing buffered nucleotide routes limit global
phosphate accounting to explicitly coupled reactions.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_arap2 import active, mobile
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_iqsec1 import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PapReset(Component):
    source = (
        "O43150 PMID 10022920 recombinant PAP strong ARF5 and weak "
        "ARF6 GAP activity. Select plasma membrane fraction with "
        "permissive phospholipids in addition to basal reset. Assume "
        "equal 1 U competition scales, 1/T turnover for ARF5 and "
        "illustrative tenfold slower ARF6. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    off5: Stock = reads_amount(U)
    off6: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    fast = parameter(1 / T, nonnegative=True)
    slow = parameter(0.1 / T, nonnegative=True)
    _scale = enzyme / (1 * U + five + six)
    reset5 = cycle(rate=fast * _scale * five, per_cycle=[move(1, five, off5), form(1, pi)],
                   publish_extent=True)
    reset6 = cycle(rate=slow * _scale * six, per_cycle=[move(1, six, off6), form(1, pi)],
                   publish_extent=True)


pap = cell.stock(cytosol, "surface_asap2", U)
parts: tuple[Component, ...] = (
    PapReset(enzyme=pap, five=gtp, six=active, off5=gdp, off6=mobile, pi=phosphate_c),
    synthesis(pap, 0 * U / T, source="Optional surface-associated ASAP2 delivery."),
    degradation(pap, 0.1 / T, source="Borrow ARAP2 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {pap: 0 * U}
