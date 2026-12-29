"""MAR06717. Human placental enzyme oxidized 5-hydroxytryptophan
(PMC1152665). Conditional cytosolic IDO1 with supplied active heme
and maintained reducing environment. Only track this minor substrate
in an isolated 5-HTP pulse. Assume a 0.1/(U² T) dilute coefficient
to keep this branch slower than DDC at unit inputs. Borrow the AFMID
1/(U T) coefficient for formyl loss, with water and protons buffered.
For every C11 diverted from serotonin, retain C10 separately from
KMO product and return C1 to the shared formate stock.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l02_afmid import afmid, formate
from runs.contributions.l09_ddc import htp
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l09_turnover import Access


class HydroxyFormylRemoval(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    htp: Stock = reads_amount(U)
    afmid: Stock = reads_amount(U)
    formate: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    oxidation = parameter(0.1 / (U * U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    open_ring = cycle(rate=oxidation * active * htp * oxygen,
                      per_cycle=[spend(1, htp), spend(1, oxygen), form(1, intermediate)])
    hydrolyse = cycle(rate=cleavage * afmid * intermediate,
                      per_cycle=[spend(1, intermediate), form(1, product), form(1, formate)],
                      publish_extent=True)


active = cell.stock(cytosol, "active_ido1", U)
intermediate = cell.stock(cytosol, "5_hydroxy_n_formylkynurenine", U)
product = cell.stock(cytosol, "5_hydroxykynurenine", U)
reaction = HydroxyFormylRemoval(
    active=active,
    intermediate=intermediate,
    product=product,
    htp=htp,
    afmid=afmid,
    formate=formate,
    oxygen=oxygen,
)
parts: tuple[Component, ...] = (reaction, Access(pool=htp).named("five_htp_access"), *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="Optional active cohort with no ongoing supply."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    intermediate: 0 * U,
    product: 0 * U,
}
