"""MAR06409 P09622. Interpret lipoamide as the GCSH arm for
this glycine metabolism claim. Reuse l03_gldc's FAD-loaded E3,
forward regeneration and assigned turnover. The reported total
2.34 million DLD copies per primary hepatocyte (PMID 35579278
EV2 Tab3 row 3334) cannot be allocated entirely to this complex.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_gldc import dld, oxidized, dithiol, nad, nadh
from runs.contributions.l09_turnover import Access


class GCSHReduction(Component):
    source = (
        "PMC4742739 discusses an estimated apparent K of 0.0766 for "
        "dithiol oxidation at pH 7, 25 C from midpoint potentials. "
        "One H+ released gives 0.766 at illustrative pH 8. Borrow "
        "this estimate for bound arms, ignoring protein and pH effects "
        "on the enzyme. Invert against forward 1/(U² T)."
    )
    enzyme: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    open_arm: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    k = parameter((1 / 0.766) / (U * U * T), nonnegative=True)
    reduce = cycle(rate=k * enzyme * ring * donor,
                   per_cycle=[move(1, ring, open_arm), move(1, donor, spent)], publish_extent=True)


route = GCSHReduction(enzyme=dld, ring=oxidized, open_arm=dithiol, donor=nadh, spent=nad)
parts: tuple[Component, ...] = (
    route, Access(pool=oxidized).named("lipoyl_gcsh_access"),
)
# At equal glycine input compare increased NADH. Every arm withheld
# from GLDC costs one NADH. Total H and total NAD(H) are conserved
# across the two opposing DLD transfers.
start: dict[Stock, Quantity] = {}
