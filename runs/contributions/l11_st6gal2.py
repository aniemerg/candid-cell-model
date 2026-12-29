"""Optional Golgi oligosaccharide pulse competing with ST3GAL4.

Supply free LacNAc, luminal donor and cytosolic CMP-Neu5Ac with
initial luminal CMP withheld. Compare SLC35A1 exchange and glycopeptide
priming with ST6GAL2 off. One modified acceptor retains one Neu5Ac
and releases one CMP. Keep product in the Golgi during the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock, cmp
from runs.contributions.l06_st6galnac2 import donor
from runs.protein_turnover import synthesis, degradation


class OligosaccharideCap(Component):
    source = (
        "Q96JF0 RHEA:52104. PMIDs 12235148 and 12603328 support "
        "human ST6GAL2 on oligosaccharides. Use the free LacNAc "
        "Km 0.71 mM, excluding the octyl analog and protein-linked "
        "sites. Assume 1 mM per U within the lumen, linear donor "
        "response, buffered protons and 1/T turnover at unit donor "
        "and saturating acceptor to compare with ST3GAL4."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * donor * acceptor / (acceptor + 0.71 * U),
                     per_cycle=[move(1, acceptor, product), move(1, donor, released)],
                     publish_extent=True)


enzyme = golgi_stock("active_st6gal2")
acceptor = golgi_stock("soluble_lacnac")
product = golgi_stock("soluble_26_sialyl_lacnac")
route = OligosaccharideCap(enzyme=enzyme, donor=donor, acceptor=acceptor, product=product, released=cmp)
supply = synthesis(enzyme, 0.05 * U / T, source="Assume delivery balancing unit active Golgi enzyme.")
loss = degradation(enzyme, 0.05 / T, source="Borrow GALNT1 20 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, acceptor: 0 * U, product: 0 * U}
