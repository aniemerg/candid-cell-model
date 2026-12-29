"""CPX-2811 Description and roster. P15291-2, P00709 and calcium have
unresolved multiplicities. Assume one functional enzyme and one competent
alpha-lactalbumin equivalent per active set, calcium and Mn implicit.

PMC2365515 Fig 11 and refs 100–103 summarize about a thousand-fold
decrease in glucose Km on alpha-lactalbumin binding. Neglect free-enzyme
glucose flux in a low-glucose window. Exclusive acceptor routing is a
limiting case. A change in Km does not give a turnover ratio.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.protein_turnover import degradation, synthesis


class LactoseAssembly(Component):
    source = (
        "Assume 1 T association at unit inputs and 2 T residence, intermediate "
        "between Golgi processing and protein turnover. Only free enzyme retires."
    )
    enzyme: Stock = reads_amount(U)
    modifier: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    allocation = share(donor, capacity=ceiling * donor, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * modifier,
                 per_cycle=[spend(1, enzyme), spend(1, modifier), form(1, assembled)])
    split = cycle(rate=release * assembled,
                  per_cycle=[spend(1, assembled), form(1, enzyme), form(1, modifier)])


class GalTransfer(Component):
    source = (
        "One UDP-Gal and one accessible acceptor per transfer to product and "
        "shared Golgi UDP. Set equal illustrative 1 T processing times at "
        "unit inputs to isolate competition, as in l03_dystroglycan."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * active * donor * acceptor,
                     per_cycle=[move(1, donor, released), move(1, acceptor, product)],
                     publish_extent=True)


free = golgi_stock("b4galt1_short")
lactalbumin = golgi_stock("alpha_lactalbumin")
bound = golgi_stock("cpx2811")
gal = golgi_stock("udp_galactose")
glucose = golgi_stock("glucose")
lactose = golgi_stock("lactose")
site = golgi_stock("terminal_glcnac")
modified = golgi_stock("terminal_lacnac")
assembly = LactoseAssembly(enzyme=free, modifier=lactalbumin, assembled=bound, donor=gal)
milk = GalTransfer(active=bound, donor=gal, acceptor=glucose, product=lactose,
                   released=udp).named("milk_lactose")
glycan = GalTransfer(active=free, donor=gal, acceptor=site, product=modified,
                     released=udp).named("glycoprotein_lacnac")
supply = synthesis(free, 0.05 * U / T, source="Balance free loss at 1 U before recruitment.")
loss = degradation(free, 0.05 / T, source="Borrow 20 T lifetime from Golgi processing model.")
parts: tuple[Component, ...] = (assembly, milk, glycan, supply, loss)
# Synthetic donor and glycoprotein pulse. Add glucose and modifier for lactation.
start: dict[Stock, Quantity] = {
    free: 1 * U, gal: 1 * U, site: 1 * U, modified: 0 * U,
    lactalbumin: 0 * U, bound: 0 * U, glucose: 0 * U, lactose: 0 * U,
}
