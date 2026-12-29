"""Conditional pancreatic PP-cell pulse, separate from neuronal cargo.

PMID 849991, human pancreatic immunoelectron microscopy localizes PP
to granules. P01298 and PMID 2997153 support secretion. Begin after
peptide maturation and granule priming. Each input unit is one releasable
granule containing a standard load of mature pancreatic polypeptide,
not one peptide. Track luminal cargo into extracellular loads and the
emptied membrane separately. No assumptions about receptor expression.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions import l11_cadps2 as dc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PancreaticRelease(Component):
    source = (
        "Borrow l11_cadps2 fusion at 2/T for unit calcium signal and "
        "unit ready SNARE abundance. In this context interpret existing "
        "sets as endocrine dense-core machinery, returned by the same "
        "NSF step. No dependence on neuronal CADPS2 assumed. Limit total "
        "SNARE demand to that same reference rate."
    )
    loaded: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(ready, capacity=ceiling * ready, grant=proportional)
    fusion = parameter(2 / (U * U * T), nonnegative=True)
    release = cycle(rate=fusion * calcium * loaded * ready,
                    per_cycle=[move(1, loaded, empty), form(1, outside), move(1, ready, cis)],
                    publish_extent=True)


loaded = cell.stock(cytosol, "primed_ppy_granules", U)
empty = cell.stock(cytosol, "fused_ppy_granule_membrane", U)
outside = cell.stock(cytosol, "extracellular_pancreatic_polypeptide_loads", U)
parts: tuple[Component, ...] = (
    PancreaticRelease(loaded=loaded, empty=empty, outside=outside, calcium=dc.calcium,
                      ready=dc.ready, cis=dc.cis),
)
start: dict[Stock, Quantity] = {loaded: 0 * U, empty: 0 * U, outside: 0 * U}
