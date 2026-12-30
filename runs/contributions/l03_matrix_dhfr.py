"""Human-GEM MAR04335 with DHFR identity from doi:10.1096/fj.202401039RR.

Use a conditional mitochondrial fraction of P00374. HepG2 work supports
DHFR-derived activity, so DHFR2 RNA does not count as enzyme. Niu et al.
PMID 35579278 EV2 Tab3 row 2949 estimate 62900 molecules per primary
hepatocyte overall. Neither partition nor activity can be inferred.
Vary the imported cohort at matched MTO1 input. Net DHF reduction
restores one THF for SHMT2 and oxidizes one NADPH per turnover.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_mto1 import dhf
from runs.contributions.l03_p5cs import nadp, nadph
from runs.contributions.l09_dmgdh import thf
from runs.contributions.l09_turnover import Access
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
    folate: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tetra: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    ratio = parameter(1.78e-5, nonnegative=True)
    # MAR04656. PMC2730961 Table 2, highest human liver extract
    # activity at pH 7.4 was 0.02 nmol THF/min/g wet liver for folic
    # acid, 1300-fold below DHF. Borrow the ratio for the limiting
    # first reduction only, assuming equal dilute scaling. Matrix
    # transport and the absolute mitochondrial rate are unknown.
    relative = parameter(1 / 1300, nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # Apply identical attenuation to the two directions of a reversible step.
    # DHFR P00374, human apparent Km 2.7 uM for dihydrofolate, PMID 15039552, 19196009, 21876184.
    # Assume 10 micromolar per U for dihydrofolate. Retain the original low-substrate slope.
    apparent_dhfr_di = parameter(0.27 * U, within=(1e-8, 100000))
    # DHFR P00374, human apparent Km 4 uM for NADPH, PMID 15039552, 19196009, 21876184.
    # Assume 100 micromolar per U for nadph. Retain the original low-substrate slope.
    apparent_dhfr_reduced = parameter(0.04 * U, within=(1e-8, 100000))
    first = cycle(rate=k * relative * enzyme * folate * reduced,
                  per_cycle=[move(1, folate, di), move(1, reduced, oxidized)], publish_extent=True)
    recover = cycle(rate=(k * enzyme * di * reduced)
                 * apparent_dhfr_di / (apparent_dhfr_di + di)
                 * apparent_dhfr_reduced / (apparent_dhfr_reduced + reduced),
                    per_cycle=[move(1, di, tetra), move(1, reduced, oxidized)], publish_extent=True)
    reverse = cycle(rate=(k * ratio * enzyme * tetra * oxidized)
                 * apparent_dhfr_di / (apparent_dhfr_di + di)
                 * apparent_dhfr_reduced / (apparent_dhfr_reduced + reduced),
                    per_cycle=[move(1, tetra, di), move(1, oxidized, reduced)], publish_extent=True)


active = cell.stock(matrix, "active_dhfr", U)
folate = cell.stock(matrix, "folic_acid", U)
route = MitochondrialDHFR(enzyme=active, folate=folate, di=dhf, tetra=thf, reduced=nadph, oxidized=nadp)
# DHFR forms a 2-chain enzyme. Mature DHFR counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
dhfr_assembly = homomer(
    "DHFR", matrix, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P00374 (DHFR), RHEA:15009. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route, Access(pool=dhf).named("matrix_dhf_access"),
    synthesis(dhfr_assembly.chain, 0 * U / T, source="Follow a finite imported cohort only."),
    degradation(active, 0.05 / T, source="Borrow cytosolic illustrative 20 T lifetime."),
)
# Compare equal local folate versus DHF pulses with imported DHFR.
# A completed folate-to-THF passage costs two NADPH. Interception
# by FPGS after one reduction retains the DHF backbone in longer tails.
start: dict[Stock, Quantity] = {active: 0 * U, folate: 0 * U}
parts = (*parts, *dhfr_assembly.parts)
start.update(dhfr_assembly.start)
