"""Model a late endosomal step within the existing IDS transit delay.

Q9UEU0 rows 739554-55 (IDA). PMID 11101518 identified STX7, STX8,
VTI1B and VAMP8 in homotypic late endosome fusion and observed slower
EGF delivery to lysosomes after interference with this machinery. Assume
that this upstream step also affects the IDS pulse. Do not assign the
same quartet to direct lysosome fusion or to the VAMP7 pigment route.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_nagpa import diester, monoester
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalPairing(Component):
    source = (
        "Count reversible fusion-competent opportunities, not postfusion "
        "cis complexes. Lump STX7/STX8 and accessible endosomal VAMP8 into "
        "one partner set. Assume rapid reuse during the dilute pulse. "
        "Both sorted glycoforms see the same per-cargo arrival hazard."
    )
    vti: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    covered: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    assemble = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pair = cycle(rate=assemble * vti * partners,
                 per_cycle=[spend(1, vti), spend(1, partners), form(1, competent)])
    split = cycle(rate=release * competent,
                  per_cycle=[spend(1, competent), form(1, vti), form(1, partners)])
    # Match IDSDelivery's 1/T at reference 0.5 U paired. Allow slower
    # transit without homotypic mixing. Magnitudes illustrative.
    bypass = parameter(0.25 / T, nonnegative=True)
    mixing = parameter(1.5 / (U * T), nonnegative=True)
    hazard = bypass + mixing * competent
    first = share(covered, capacity=hazard * covered, grant=proportional)
    second = share(exposed, capacity=hazard * exposed, grant=proportional)


vti = cell.stock(cytosol, "available_vti1b", U)
partners = cell.stock(cytosol, "endosomal_stx7_stx8_vamp8", U)
competent = cell.stock(cytosol, "vti1b_paired_sites", U)
pairing = EndosomalPairing(vti=vti, partners=partners, competent=competent,
                            covered=diester, exposed=monoester)
parts: tuple[Component, ...] = (pairing,)
# Start at assembly equilibrium. VTI1B and partner totals each include
# competent. Lower VTI1B with partners conserved to delay active IDS arrival.
start: dict[Stock, Quantity] = {vti: 0.5 * U, partners: 0.5 * U, competent: 0.5 * U}
