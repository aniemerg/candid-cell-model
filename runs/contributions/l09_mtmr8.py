"""Q96EF0, RHEA:39019. UniProt reports Km 16.64 micromolar for
PI(3,5)P2 (PMID 26143924, phosphatase domain study). This is not a
PI3P constant or membrane density. No mapping from U of accessible
patches to assay volume is known. Keep both affinity scales illustrative.

PMID 22647598 supports PI3P turnover with MTMR9. Here model a separate
MTMR8 catalytic cohort without allocating the MTMR6-bound MTMR9.
HeLa autolysosome phenotypes (doi:10.1083/jcb.201909073) motivate a
late compartment scenario. Access to the SPG11 patch is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mtmr6 import bis, five, plain
from runs.contributions.l09_spg11 import patch
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class LipidHydrolysis(Component):
    source = (
        "Assume equal 1 U half-saturation scales and mutually exclusive "
        "substrates. Set 1/T turnover from the l03_mtmr6 preferred "
        "unit-input scale without transferring its substrate preference. "
        "One D3 phosphate released per event, water buffered."
    )
    enzyme: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _hazard = turnover * enzyme / (half + mono + bis)
    strip = cycle(rate=_hazard * mono,
                  per_cycle=[spend(1, mono), form(1, plain), form(1, pi)])
    convert = cycle(rate=_hazard * bis,
                    per_cycle=[spend(1, bis), form(1, five), form(1, pi)])


enzyme = cell.stock(cytosol, "late_endosome_accessible_mtmr8", U)
parts: tuple[Component, ...] = (
    LipidHydrolysis(enzyme=enzyme, mono=patch, bis=bis, plain=plain, five=five, pi=phosphate_c),
    Access(pool=bis).named("late_endosome_bis_access"),
    # The cohort is now assembled from free MTMR8 and the shared MTMR9
    # adaptor in l06b_mtmr8_mtmr9, following PMID 22647598, so the named
    # MTMR9-bound catalyst of R-HSA-6809320 is the form that runs these
    # cycles. The effective delivery this module used to add absorbed that
    # assembly and keeping it would give the cohort two births; it is
    # removed and retirement stays here, its one owner. Dissociation there
    # and retirement here both draw on the cohort, so it needs the one
    # shared-access policy below, declared with the stock. No import of
    # that module is added here, so nothing points back into it.
    Access(pool=enzyme).named("mtmr8_mtmr9_cohort_access"),
    degradation(enzyme, 0.05 / T, source="Borrow MTMR6 effective 20 T lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U}
