"""A MUC1a-like interpretation of the l01_galnt1 site pulse.

Q8N3T1 row 539525 (TAS). PubChem Protein Q8N3T1 reports Muc1a peptide
preference and weaker activity than GALNT2. Treat bare as an accessible
Ser/Thr cohort compatible with both initiating enzymes and later C1GALT1,
without extrapolating to every site of an intact mucin. Count sites only.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_galnt1 import bare, donor, initiated
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.protein_turnover import degradation, synthesis


class MucinInitiation(Component):
    source = (
        "Assume permissive Mn and a modest additional activity of one "
        "quarter the l01_galnt1 rate. This is a sensitivity assumption, "
        "not a measured GALNT15 to GALNT1 ratio. Share one mobilizable "
        "UDP-GalNAc pool per T with chondroitin synthesis. Allow up to "
        "two bare-site pools per T so donor competition can limit first."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    supply = parameter(1 / T, nonnegative=True)
    exposure = parameter(2 / T, nonnegative=True)
    donors = share(sugar, capacity=supply * sugar, grant=proportional)
    sites = share(acceptor, capacity=exposure * acceptor, grant=proportional)
    transfer = cycle(rate=activity * enzyme * sugar * acceptor,
                     per_cycle=[move(1, sugar, released), move(1, acceptor, product)],
                     publish_extent=True)


enzyme = golgi_stock("active_galnt15")
reaction = MucinInitiation(enzyme=enzyme, sugar=donor, acceptor=bare, product=initiated, released=udp)
supply = synthesis(enzyme, 0.05 * U / T, source="Assume balanced delivery at 1 U.")
loss = degradation(enzyme, 0.05 / T, source="Borrow the existing GALNT1 lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# With 0.5 U bare, the sum of both transfer extents counts initiated
# sites plus those already converted to core 1 in the isolated pulse.
start: dict[Stock, Quantity] = {enzyme: 1 * U}
