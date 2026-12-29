"""R-HSA-9708327 and PMID 19332886, cytosolic ANG cleavage.
PMID 29970597, human cells and nuclease assays, supports reduced
susceptibility of queuosine-bearing Asn tRNA. Apply a cohort-average
protection factor only to the separate NARS1 pulse. The independent
pooled His/Asn decoding cohort does not supply these carriers.

Count each cut as one lost intact tRNA and a pair of complementary
halves. Follow eEF1A delivery via l06_asn_delivery. Treat charged
and ternary states as inaccessible for this comparison. No inference
of stress from occupancy or initiation effect from cleavage products.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_asptrna import ang
from runs.contributions.l06_nars1 import free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AsnCleavage(Component):
    source = (
        "Assume low substrate demand, buffered solvent and 1/T cut at "
        "unit active ANG. Borrow a twofold protection scale from Asp "
        "transit. Illustrative 50 percent Q occupancy represents rapid "
        "mixing, with no calibrated modification frequency."
    )
    enzyme: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    modified = parameter(0.5, within=(0, 1))
    protection = parameter(0.5, within=(0, 1))
    cut = cycle(rate=activity * enzyme * carrier * (1 - protection * modified),
                per_cycle=[spend(1, carrier), form(1, five), form(1, three)], publish_extent=True)


five = cell.stock(cytosol, "asn_trna_5prime_half", U)
three = cell.stock(cytosol, "asn_trna_3prime_half", U)
parts: tuple[Component, ...] = (
    AsnCleavage(enzyme=ang, carrier=free, five=five, three=three),
    Access(pool=free).named("asn_trna_access"),
)
start: dict[Stock, Quantity] = {five: 0 * U, three: 0 * U}
