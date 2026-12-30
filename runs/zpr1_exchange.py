"""Optional GTP hydrolysis in productive EEF1A1 folding.

Select HYDROLYSIS before construction. This replaces the original
ZPR1 reaction, which delivered the GTP-bound factor directly.
Human interaction evidence (PMID 9852145) and yeast chaperone work
(PMIDs 36630955, 37597513) motivate this sensitivity case. Assume
one GTP hydrolysis with a permissive co-chaperone. The release of
GDP-bound human EEF1A1, visit count and rates are assumptions.

Release returns the free chaperone. The product uses the GDP stock of
l06_eef1b and needs nucleotide exchange to deliver an aminoacyl-tRNA.
Hydrolysis releases phosphate. GDP remains on the factor until exchange.
A free GTP already used in folding cannot also serve as exchange input.
"""

from cellmodel import Component, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend


HYDROLYSIS = False
RELEASE = 2


def replacing(old, parts, start):
    from runs.contributions.l06_eef1b import inactive
    from runs.contributions.l10_nak import phosphate_c
    from runs.expression_inventory import cytosol
    from runs.nuclear_inventory import cell

    class ProductiveFold(Component):
        source = __doc__
        active: Stock = reads_amount(U)
        unfolded: Stock = reads_amount(U)
        bound: Stock = reads_amount(U)
        gtp: Stock = reads_amount(U)
        phosphate: Stock = reads_amount(U)
        folded_gdp: Stock = reads_amount(U)
        ceiling = parameter(2 / T, nonnegative=True)
        access = share(active, capacity=ceiling * active, grant=proportional)
        encounter = parameter(1 / (U * T), nonnegative=True)
        maturation = parameter(1 / (U * T), nonnegative=True)
        capture = cycle(
            rate=encounter * active * unfolded,
            per_cycle=[spend(1, active), move(1, unfolded, bound)],
        )
        if RELEASE:
            retained: Stock = reads_amount(U)
            release = parameter(RELEASE / T, nonnegative=True)
            hydrolyze = cycle(
                rate=maturation * bound * gtp,
                per_cycle=[move(1, bound, retained), spend(1, gtp), form(1, phosphate)],
                publish_extent=True,
            )
            fold = cycle(
                rate=release * retained,
                per_cycle=[move(1, retained, folded_gdp), form(1, active)],
                publish_extent=True,
            )
        else:
            fold = cycle(
                rate=maturation * bound * gtp,
                per_cycle=[move(1, bound, folded_gdp), spend(1, gtp),
                           form(1, phosphate), form(1, active)],
                publish_extent=True,
            )

    extras = {}
    if RELEASE:
        retained = cell.stock(cytosol, "zpr1_folded_eef1a1_gdp", U)
        start[retained] = 0 * U
        extras["retained"] = retained
    new = ProductiveFold(
        active=old.active, unfolded=old.unfolded, bound=old.bound, gtp=old.gtp,
        phosphate=phosphate_c, folded_gdp=inactive, **extras,
    ).named("zpr1_folding_exchange")
    if sum(p is old for p in parts) != 1:
        raise ValueError("Expected one ZPR1 folding reaction")
    return new, tuple(new if p is old else p for p in parts)
