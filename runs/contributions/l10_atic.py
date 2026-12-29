"""Compare IMP delivery to ADSS2 and IMPDH1 with and without ATIC
at matched PAICS flux. Each completed ribonucleotide uses a second
formyl carbon beyond the earlier GART step. Include FAICAR in both
the purine and transferred carbon counts. Release THF at transfer,
before ring closure. MTHFD1 bears the ATP cost of formate activation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_shmt1 import thf
from runs.contributions.l06_mthfs import donor
from runs.contributions.l10_paics import aicar
from runs.contributions.l12_impdh1 import imp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PurineRingCompletion(Component):
    source = (
        "MAR04338 downstream. Human ATIC P31939 PMID 10985775, "
        "10-formyl-THF donor and bifunctional transformylase and "
        "IMP cyclohydrolase. Assume active dimers with independent "
        "domains, solvent-accessible FAICAR, buffered water and "
        "protons, unit half scales and 1/T each for matched capacity."
    )
    dimer: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    formyl: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transfer = parameter(1 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    donate = cycle(
        rate=transfer * dimer * precursor / (1 * U + precursor) * formyl / (1 * U + formyl),
        per_cycle=[move(1, precursor, intermediate), move(1, formyl, carrier)], publish_extent=True,
    )
    close_ring = cycle(
        rate=closure * dimer * intermediate / (1 * U + intermediate),
        per_cycle=[move(1, intermediate, product)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_atic_dimer", U)
faicar = cell.stock(cytosol, "faicar", U)
route = PurineRingCompletion(dimer=active, precursor=aicar, formyl=donor, carrier=thf,
                             intermediate=faicar, product=imp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume assembled supply balancing 1 U dimers."),
    degradation(active, 0.05 / T, source="Borrow PAICS illustrative lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, faicar: 0 * U}
