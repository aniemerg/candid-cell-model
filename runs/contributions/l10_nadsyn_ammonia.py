"""Human-GEM MAR04261. Compete with GLUL for cytosolic ammonium
at low glutamine. Count one nitrogen and one NaAD per new NAD.
Unlike l06_nadsyn1, this branch returns no glutamate. One AMP and
one PPi released by either route. Buffer proton exchange.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l06_nadsyn1 import active, naad
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l12_upb1 import ammonium


class FreeNitrogenAmidation(Component):
    source = (
        "UniProt human Q6IA69 ammonium Km 13.1 mM. Count total ammonia "
        "at GLUL scale 1 mM/U. Give channeled glutamine priority. Use "
        "only the remaining fraction of l06_nadsyn1 capacity with its "
        "1 U ATP, NaAD and glutamine half points and 1/T ceiling."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    preferred: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(13.1 * U, within=(0.001, 1000))
    _unused = turnover * enzyme * (1 * U) / (1 * U + preferred)
    amidate = cycle(
        rate=_unused * precursor / (1 * U + precursor) * atp / (1 * U + atp)
             * nitrogen / (km + nitrogen),
        per_cycle=[move(1, precursor, product), spend(1, nitrogen), move(1, atp, amp), form(1, ppi)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    FreeNitrogenAmidation(enzyme=active, precursor=naad, product=nad, nitrogen=ammonium,
                          preferred=glutamine, atp=atp_c, amp=amp, ppi=ppi),
    Access(pool=naad).named("cytosolic_naad_access"),
)
start: dict[Stock, Quantity] = {}
