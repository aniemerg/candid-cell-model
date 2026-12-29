"""Human-GEM 2.2.0 MAR06939 (CC BY 4.0) has SAT1 in peroxisomes.
Keep reversible acetylation in l10_ssat and assign the peroxisomal
step to PAOX instead. Compare reverse acetyl transfer, HDAC10 and
putrescine availability as PAOX varies. Count the acetyl group with
the terminal three-carbon fragment. One peroxide per shortened amine.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_catalase import peroxisome, oxygen, peroxide
from runs.contributions.l06_sat1_spermine import n1 as acetyl_spermine
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ssat import n1 as acetyl_spermidine
from runs.contributions.l11_putrescine import inside, spermidine
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PolyamineRecovery(Component):
    source = (
        "PAOX_HUMAN EC 1.5.3.13, PMID 12477380. Assume rapid "
        "peroxisomal access and amine return without resolving "
        "transport. Use shared 1 U substrate and oxygen midpoints "
        "and 1/T turnover at saturation. FAD retained, water buffered."
    )
    enzyme: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _scale = turnover * enzyme * gas / (1 * U + gas) / (1 * U + long + short)
    recover_tri = cycle(rate=_scale * long,
                        per_cycle=[move(1, long, tri), move(1, gas, oxidant), form(1, fragment)],
                        publish_extent=True)
    recover_di = cycle(rate=_scale * short,
                       per_cycle=[move(1, short, di), move(1, gas, oxidant), form(1, fragment)],
                       publish_extent=True)


active = cell.stock(peroxisome, "active_paox", U)
fragment = cell.stock(peroxisome, "3_acetamidopropanal", U)
parts: tuple[Component, ...] = (
    PolyamineRecovery(enzyme=active, long=acetyl_spermine, short=acetyl_spermidine,
                      tri=spermidine, di=inside, fragment=fragment, gas=oxygen, oxidant=peroxide).named("paox_polyaminerecovery"),
    Access(pool=acetyl_spermine).named("n1_acetylspermine_access"),
    synthesis(active, 0 * U / T, source="Optional mature peroxisomal enzyme pulse."),
    degradation(active, 0.05 / T, source="Borrow illustrative ACOX2 20 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, fragment: 0 * U}
