"""Initiate a proteoglycan linker from the shared Golgi UDP-xylose pool.

Q9H1B5 RHEA:50192. PMID 18023272 reports a 1.9 micromolar Km for
a modified bikunin peptide with soluble recombinant human XT-II
and a requirement for Mg or Mn. Restrict this comparison to membrane
enzyme with permissive metal and an accessible protein serine per
chain. Leave soluble enzyme and nucleotide inhibition unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_b4galt7 import xyl
from runs.contributions.l03_dystroglycan import golgi_stock, udp, xylose
from runs.protein_turnover import degradation, synthesis


class LinkerInitiation(Component):
    source = (
        "Assume a high-affinity reporter with 2 micromolar per U for "
        "peptide sites alone, giving 0.95 U half-response. Linear donor "
        "regime. Match B4GALT7 1/T scale with saturating sites and unit "
        "UDP-Xyl. Use current xylose allocation with EGF extension."
    )
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    half = parameter(0.95 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * donor * site / (half + site),
                     per_cycle=[move(1, site, product), move(1, donor, released)], publish_extent=True)


active = golgi_stock("active_xylt2")
site = golgi_stock("linker_eligible_serine")
route = LinkerInitiation(enzyme=active, site=site, donor=xylose, product=xyl, released=udp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Assume balanced Golgi insertion at 1 U."),
    degradation(active, 0.1 / T, source="Borrow B4GALT7 10 T residence."),
)
# Replace preformed Xyl-Ser input with bare sites. Compare first Gal
# addition and competing GXYLT1 transfer across XT-II supply. Count
# one retained xylose and one released UDP per new linker.
start: dict[Stock, Quantity] = {active: 1 * U, site: 0 * U}
