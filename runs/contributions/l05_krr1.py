"""Q13601 PMID 34516797, human SSU processome. Test the early
Krr1-Rps14-Fap7 delivery hypothesis from yeast platform assembly
(doi:10.1038/s41467-017-02199-4) with human AK6:RPS14.
Use a partial pre-A1 particle lacking KRR1 and uS11 in place of
equal ordinary pre-A1 input. Use the RIOK1 direct downstream
route for this cohort, leaving late RPS14 delivery for separate
inputs only. Count one KRR1 per completed reusable processome
set and one uS11 per small subunit produced through this path.

Vary nuclear KRR1 at fixed AK6 supply. Follow A1 cleavage and
free AK6 for nucleotide exchange. Borrow l05_rps14 reversible
capture and one ATP per delivery, 1 T encounters at unit partners.
Use a closed KRR1 pulse, not whole-protein hepatocyte turnover."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import move
from runs.contributions.l05_rps14 import bound, active, rio
from runs.contributions.l05_processome import pre
from runs.contributions.l09_turnover import Access


class PlatformAssembly(Component):
    source = __doc__
    krr1: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ak6: Stock = reads_amount(U)
    pre: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    maturation = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(rate=capture * krr1 * pair,
                 per_cycle=[move(1, pair, loaded), spend(1, krr1)])
    detach = cycle(rate=release * loaded,
                   per_cycle=[move(1, loaded, pair), form(1, krr1)])
    deliver = cycle(rate=maturation * loaded * waiting * atp,
                    per_cycle=[move(1, waiting, pre), spend(1, loaded), form(1, ak6),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


krr1 = cell.stock(nucleus, "free_krr1", U)
loaded = cell.stock(nucleus, "krr1_ak6_rps14", U)
waiting = cell.stock(nucleus, "pre_a1_lacking_krr1_rps14", U)
reaction = PlatformAssembly(
    krr1=krr1,
    loaded=loaded,
    waiting=waiting,
    pair=bound,
    ak6=active,
    pre=pre,
    atp=rio.atp_c,
    adp=rio.adp_c,
    pi=rio.phosphate_c,
)
parts: tuple[Component, ...] = (reaction, Access(pool=loaded).named("krr1_platform_access"),)
start: dict[Stock, Quantity] = {
    krr1: 0 * U,
    loaded: 0 * U,
    waiting: 0 * U,
}
