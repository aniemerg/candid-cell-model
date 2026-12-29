"""Q9UN88 RHEA:29823. Human alpha3-beta1-theta in oocytes,
PMID 16412217. Assume two alpha3-beta1 pairs plus one theta per
pentamer. This tracked configuration is hypothetical. GABA EC50
81 versus 200 µM with gamma2. Transfer only the 81/200 ratio to
the existing gamma2 gate, holding release fixed. No inference of
native stoichiometry or receptor location from the potency shift.

Compare gamma2 delivery and KCC2 exchange with varied theta at
fixed alpha3-beta1 supply. Count two pairs and one theta per
particle through COPII transit and opening, and two GABA per open
receptor. No subunit turnover over the short pulse. Count chloride
on both sides with equal volumes at zero voltage.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_gabaa as g, l11_copii as coat
from runs.contributions.l03_gaba312 import Alpha3Channel, pair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ThetaAssembly(Component):
    source = "Borrow GABRE encounter and 2/T pair allocation scales."
    paired: Stock = reads_amount(U)
    theta: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=association * paired * paired * theta,
                     per_cycle=[spend(2, paired), spend(1, theta), form(1, complete)], publish_extent=True)


class ThetaGate(Alpha3Channel):
    source = "Use two-ligand midpoint sqrt(release/binding) = 0.405 U and gamma2 Cl passage."
    binding = parameter(((200 / 81) ** 2) / (U * U * T), nonnegative=True)
    activate = cycle(rate=binding * Alpha3Channel.shut * Alpha3Channel.ligand * Alpha3Channel.ligand,
                     per_cycle=[spend(1, Alpha3Channel.shut), spend(2, Alpha3Channel.ligand),
                                form(1, Alpha3Channel.opened)])


theta = cell.stock(cytosol, "er_gabrq", U)
er, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "gaba_31theta_" + label, U)
    for label in ("er", "loaded", "outbound", "golgi", "closed", "open")
)
parts: tuple[Component, ...] = (
    ThetaAssembly(paired=pair, theta=theta, complete=er),
    Access(pool=pair).named("gaba31_pair_access"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("gabrq_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("gabrq_delivery"),
    ThetaGate(shut=closed, opened=opened, ligand=g.outside, inside=g.chloride_in, outside=g.chloride_out),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (theta, er, loaded, outbound, golgi, closed, opened)}
