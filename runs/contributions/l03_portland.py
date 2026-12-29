"""Optional early erythroid competition for zeta chains and heme.

CPX-2930 Identifiers, ECO:0000353, P02008(2), P69891(2) and four hemes.
Use the Gower pairing assumptions for zeta plus gamma. With matched
HBZ, HBE1 and HBG1 messages, vary the common heme pulse. Both pairs
retain two hemes upon tetramer dissociation. Omit heme oxidation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l03_gower as g, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EmbryonicGlobinAccess(Component):
    source = "Assume proportional allocation with a common 2/T availability ceiling."
    chain: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    chains = share(chain, capacity=ceiling * chain, grant=proportional)
    hemes = share(cofactor, capacity=ceiling * cofactor, grant=proportional)


class PortlandAssembly(Component):
    source = (
        "Manning et al. Protein Sci 2007 Fig 3A,C, human embryonic Hb gel "
        "filtration at pH 7.5. Borrow Portland-1:Gower-1 Kd ratio 0.31:2.14 "
        "for this gamma variant. Use the Gower synthetic association rate "
        "and local scale. No further dimer dissociation at this pH. "
        "https://lab.rockefeller.edu/chait/pdf/07/07_manning_prot-sci.pdf"
    )
    pair: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    kd = parameter(0.31 * U, nonnegative=True)
    join = cycle(rate=association * pair * pair, per_cycle=[spend(2, pair), form(1, complete)])
    separate = cycle(rate=association * kd * complete, per_cycle=[spend(1, complete), form(2, pair)])


message = cell.stock(cytosol, "hbg1_mrna", U)
engaged = cell.stock(cytosol, "hbg1_ribosomes", U)
gamma = cell.stock(cytosol, "free_hbg1", U)
dimer = cell.stock(cytosol, "portland1_hbg1_dimer", U)
tetramer = cell.stock(cytosol, "portland1_hbg1_tetramer", U)
supply = tr.Translation(message=message, free=tr.free, engaged=engaged, product=gamma).named("translate_hbg1")
access = EmbryonicGlobinAccess(chain=g.zeta, cofactor=g.heme)
pairing = g.GlobinPair(zeta=g.zeta, partner=gamma, heme=g.heme, dimer=dimer).named("portland1_pair")
assembly = PortlandAssembly(pair=dimer, complete=tetramer)
parts: tuple[Component, ...] = (supply, access, pairing, assembly)
# No erythroid pulse by default. Track only products of the added message.
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U, gamma: 0 * U, dimer: 0 * U, tetramer: 0 * U}
