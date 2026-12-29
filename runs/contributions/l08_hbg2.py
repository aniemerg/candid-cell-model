"""P69892. Fetal erythroid pulse with two alpha chains,
two G-gamma chains and four heme b per HbF. Use a persistent
HBG2 message as in HBG1, reading the existing alpha-globin
supply from PABPC4 and MAZ. Exclude mixed gamma variants.

At equal alpha messages and heme compare EGLN2 oxygen access
with varying HBG2 message. Count two hemes per dimer, four per
tetramer. Weight each tetramer by oxygen occupancy for the gas
balance and include consumption by other pathways.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_gower import GlobinPair, heme
from runs.contributions.l04_pabpc4 import product
from runs.contributions.l08_gower_o2 import GowerOxygen, oxygen
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FetalAssembly(Component):
    source = (
        "Manning et al., Protein Sci 2007, HbF tetramer-dimer Kd "
        "0.01 micromolar at pH 7.5. Apply to the empty G-gamma cohort "
        "as proxy, using Gower local 1 micromolar/U and association."
    )
    pair: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    kd = parameter(0.01 * U, nonnegative=True)
    join = cycle(rate=k * pair * pair, per_cycle=[spend(2, pair), form(1, complete)])
    split = cycle(rate=k * kd * complete, per_cycle=[spend(1, complete), form(2, pair)])


class FetalOxygen(GowerOxygen):
    source = (
        "Use four equal Adair steps with 1 U midpoint and 1/T "
        "escape as in Gower to isolate assembly. Omit BPG, pH "
        "responses and isoform-specific oxygen affinity."
    )


message, engaged, gamma, pair = (cell.stock(cytosol, name, U) for name in (
    "hbg2_mrna", "hbg2_ribosomes", "free_hbg2", "alpha_hbg2_dimer",
))
states = tuple(cell.stock(cytosol, f"hbg2_tetramer_{n}_oxygen", U) for n in range(5))
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=gamma).named("translate_hbg2"),
    GlobinPair(zeta=product, partner=gamma, heme=heme, dimer=pair).named("hbg2_alpha_pair"),
    # Direct pairing and AHSP displacement (l02_ahsp) both draw on free gamma.
    Access(pool=gamma).named("free_hbg2_access"),
    FetalAssembly(pair=pair, complete=states[0]),
    FetalOxygen(gas=oxygen, empty=states[0], one=states[1], two=states[2], three=states[3], full=states[4]),
    *(Access(pool=s).named(f"hbg2_oxygen_access_{n}") for n, s in enumerate(states[:-1])),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, gamma, pair, *states)}
