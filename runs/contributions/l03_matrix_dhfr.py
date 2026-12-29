"""Human-GEM MAR04335 with DHFR identity from doi:10.1096/fj.202401039RR.

Use a conditional mitochondrial fraction of P00374. HepG2 work supports
DHFR-derived activity, so DHFR2 RNA does not count as enzyme. Niu et al.
PMID 35579278 EV2 Tab3 row 2949 estimate 62900 molecules per primary
hepatocyte overall. Neither partition nor activity can be inferred.
Vary the imported cohort at matched MTO1 input. Net DHF reduction
restores one THF for SHMT2 and oxidizes one NADPH per turnover.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_mto1 import dhf
from runs.contributions.l03_p5cs import nadp, nadph
from runs.contributions.l09_dmgdh import thf
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MitochondrialDHFR(Component):
    source = (
        "Borrow cytosolic DHFR dilute scale 1/T at unit partners. "
        "NIST jpcrd453 p.569 section 7.80, 63HUE spectrophotometry, "
        "THF + NADP -> DHF + NADPH K' 1.78e-5 at pH 7, assumed 298.15 K. "
        "Use as reverse/forward ratio for buffered model with equal "
        "volumes and matched folate tails. No matrix pH adjustment."
    )
    enzyme: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tetra: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    ratio = parameter(1.78e-5, nonnegative=True)
    recover = cycle(rate=k * enzyme * di * reduced,
                    per_cycle=[move(1, di, tetra), move(1, reduced, oxidized)], publish_extent=True)
    reverse = cycle(rate=k * ratio * enzyme * tetra * oxidized,
                    per_cycle=[move(1, tetra, di), move(1, oxidized, reduced)], publish_extent=True)


active = cell.stock(matrix, "active_dhfr", U)
route = MitochondrialDHFR(enzyme=active, di=dhf, tetra=thf, reduced=nadph, oxidized=nadp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Follow a finite imported cohort only."),
    degradation(active, 0.05 / T, source="Borrow cytosolic illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
