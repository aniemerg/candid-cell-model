"""Human-GEM MAR04224 and RHEA:16814. Human KYNU expressed in
HEK-293 cells (doi:10.1111/j.1432-1033.1996.0460u.x) strongly
favours hydroxykynurenine (>200-fold by apparent Vmax/Km). Assume
a reference preferred-substrate slope 1/(U T) and 250-fold penalty
here in the dilute limit with no competing hydroxy substrate. Model
1 U available PLP-loaded sites, without converting total hepatocyte
copies. Water and H+ buffered. AFMID output competes with KYAT1
and exchange, each cleavage adds one LAT2 alanine and anthranilate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l02_afmid import kyn
from runs.contributions.l11_lat2 import alanine


class KynurenineCleavage(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    anthranilate: Stock = reads_amount(U)
    kyn: Stock = reads_amount(U)
    alanine: Stock = reads_amount(U)
    slope = parameter(1 / (250 * U * T), nonnegative=True)
    hydrolyse = cycle(
        rate=slope * active * kyn,
        per_cycle=[spend(1, kyn), form(1, alanine), form(1, anthranilate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_kynu_plp", U)
anthranilate = cell.stock(cytosol, "anthranilate", U)
reaction = KynurenineCleavage(
    active=active,
    anthranilate=anthranilate,
    kyn=kyn,
    alanine=alanine,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    anthranilate: 0 * U,
}
