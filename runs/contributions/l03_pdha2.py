"""Optional germ-cell E1 cohort enters the same active PDC inventory.

CPX-6242 Identifiers and Complex properties (ECO:0005547). The inferred
80 PDHA2 and 80 PDHB correspond to about 40 E1 tetramers at full loading.
Count available docking sites on otherwise competent cores, allowing
partial occupancy. Leave (0) cofactor multiplicity unknown. PMID 16436377
compared recombinant human PDH2 and PDH1 in a PDC assay and found similar
kinetic parameters, motivating pooling after the first decarboxylation. This loses isoform
identity and assumes the same effective PDK4 and PDP2 regulation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pdk3 import PDK3Marking, active as pdk3
from runs.contributions.l03_pdk1 import active as pdhk1
from runs.contributions.l03_pdk4 import atp_m, adp_m, pdk4, substrate, co2, intermediate
from runs.contributions.l03_pdpr import pdp1, complex_pool, mg, regulation, calcium_response, matrix_calcium
from runs.contributions.l03_pdp2 import pdp2, phosphate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class GermCellE1Assembly(Component):
    source = (
        "CPX-6242. Pair two alpha and two beta subunits per newly active E1 "
        "equivalent. Assume stable imported proteins and implicit TPP loading. "
        "A lumped assembly rate linear in both supplies gives 0.25 U/T at "
        "2 U each and one available docking site unit."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(0.0625 / (U * U * T), nonnegative=True)
    assemble = cycle(
        rate=binding * alpha * beta * vacant,
        per_cycle=[spend(2, alpha), spend(2, beta), spend(1, vacant), form(1, active)],
        publish_extent=True,
    )


class FirstPDH2Turn(Component):
    source = (
        "OPM-Q15118-P29803 and OPM-Q9P0J1-P29803. PMID 16436377 recombinant human "
        "PDH2 shows lower PDHK1, PDK4 and PDP1/2 activities. Select "
        "site 1 for PDHK1 and PDK4, assume half the PDH1 rates, and preserve "
        "the existing Mg, Ca and PDPR response for direct PDP1 "
        "hydrolysis. Use the same 0.3/(U T) E1 rate as PDH1. "
        "Buffer protons and water."
    )
    ready: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    magnesium: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    pdk1_rate = parameter(0.05 / (U * U * T), nonnegative=True)
    mark = parameter(0.05 / (U * U * T), nonnegative=True)
    recover = parameter(0.3465 / (U * T), nonnegative=True)
    entry = parameter(0.3 / (U * T), nonnegative=True)
    _pdp1 = (free * magnesium / (magnesium + regulation.k_free)
             + bound * magnesium / (magnesium + regulation.k_bound))
    # Use basal matrix PDHK1. Do not infer the effect of its
    # Thr338 mark on the testis substrate. At fixed PDK4 vary
    # PDHK1 and count one ADP per new inhibitory phosphate.
    via_pdk1 = cycle(rate=pdk1_rate * first * ready * atp,
                     per_cycle=[move(1, ready, marked), move(1, atp, adp)], publish_extent=True)
    inhibit = cycle(rate=mark * kinase * ready * atp,
                    per_cycle=[move(1, ready, marked), move(1, atp, adp)], publish_extent=True)
    # Assume removal of site 2 before site 1. Preserve the
    # reduced PDP1 slope and halve PDP2 again for a second mark
    # by analogy with l03_pdk4_second. Water buffered.
    unmark = cycle(rate=recover * (calcium_response(calcium) * _pdp1 + 0.5 * other) * double,
                   per_cycle=[move(1, double, marked), form(1, pi)], publish_extent=True)
    restore = cycle(rate=recover * calcium_response(calcium) * _pdp1 * marked,
                    per_cycle=[move(1, marked, ready), form(1, pi)], publish_extent=True)
    alternative = cycle(rate=recover * other * marked,
                        per_cycle=[move(1, marked, ready), form(1, pi)], publish_extent=True)
    decarboxylate = cycle(rate=entry * ready * pyruvate,
                          per_cycle=[move(1, ready, occupied), spend(1, pyruvate), form(1, gas)],
                          publish_extent=True)


class GermCellPDK3(PDK3Marking):
    source = (
        "OPM-Q15120-P29803. PMID 16436377 reports comparable "
        "PDK3 activity at sites 1 and 2 for PDH2 and PDH1. "
        "Carry both illustrative l03_pdk3 slopes across unchanged."
    )


double = cell.stock(matrix, "assembled_pdha2_phospho_sites_1_2", U)
ready = cell.stock(matrix, "assembled_pdha2_before_turnover", U)
marked = cell.stock(matrix, "assembled_pdha2_phospho_site1", U)
alpha = cell.stock(matrix, "free_pdha2", U)
beta = cell.stock(matrix, "free_pdhb", U)
vacant = cell.stock(matrix, "pdc_vacant_e1_sites", U)
assembly = GermCellE1Assembly(alpha=alpha, beta=beta, vacant=vacant, active=ready)
parts: tuple[Component, ...] = (
    assembly,
    GermCellPDK3(kinase=pdk3, free=ready, one=marked, two=double, atp=atp_m, adp=adp_m),
    FirstPDH2Turn(double=double, ready=ready, marked=marked, first=pdhk1, kinase=pdk4, free=pdp1, bound=complex_pool,
                  other=pdp2, magnesium=mg, calcium=matrix_calcium, atp=atp_m, adp=adp_m,
                  pi=phosphate, pyruvate=substrate, occupied=intermediate, gas=co2),
    Access(pool=ready).named("pdha2_first_turn_access"),
    Access(pool=marked).named("pdha2_reactivation_access"),
)
# Baseline excludes the germ-cell pulse. For replacement, start pdc at 0 U
# and supply 2 U alpha with these synthetic partner and vacancy reserves.
start: dict[Stock, Quantity] = {double: 0 * U, ready: 0 * U, marked: 0 * U, alpha: 0 * U, beta: 2 * U, vacant: 1 * U}
# Compare hydroxyethyl-ThDP input with PDP1 absent or present.
# Count double once for E1 and twice for phosphate. Only ready
# units supply the first turn. PDK3 can prolong the delay.
