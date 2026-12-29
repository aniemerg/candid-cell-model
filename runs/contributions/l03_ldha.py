"""P00338 RHEA:23444. Additional LDH-5 cohort distinct from A3B1.

UniProt P00338, PMID 35646544: apparent reduction Km at pH 7.4,
53.91 micromolar pyruvate and 16.38 micromolar NADH. Borrow their
ratio only, assuming equal effective volumes. Keep the buffered pH 7
equilibrium convention of l06_ldh4 so parallel routes have the same
zero-net-flux ratio. Both see MCT4 and pyruvate delivery to mitochondria.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l06_ldh4 import lactate, nad, nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class HomotetramerAssembly(Component):
    source = (
        "Count four new A chains per LDH-5, separate from implicit "
        "mixed tetramer replacement. Collapse dimer intermediates "
        "into first-order maturation with a 1 T chain residence."
    )
    chains: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    maturation = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=maturation * chains * 0.25,
                     per_cycle=[spend(4, chains), form(1, active)], publish_extent=True)


class HomotetramerExchange(Component):
    source = (
        "Assume reversible convenience kinetics with unit pyruvate "
        "and product binding scales. Set maximal reduction per tetramer "
        "to 2/T, giving 0.5/T at both substrate midpoints without products. "
        "Shared denominator and buffered protons as in LDH-4 equilibrium."
    )
    active: Stock = reads_amount(U)
    pyr: Stock = reads_amount(U)
    lac: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    kh = parameter((16.38 / 53.91) * U, within=(0.001, 1000))
    _den = (1 * U + pyr) * (kh + reduced) + kh * (lac + oxidized + lac * oxidized / (1 * U))
    _common = turnover * active / _den
    reduce = cycle(
        rate=_common * pyr * reduced,
        per_cycle=[spend(1, pyr), spend(1, reduced), form(1, lac), form(1, oxidized)],
        publish_extent=True,
    )
    oxidize = cycle(
        rate=_common * 0.000111 * lac * oxidized,
        per_cycle=[spend(1, lac), spend(1, oxidized), form(1, pyr), form(1, reduced)],
        publish_extent=True,
    )


message, engaged, chains, active = (
    cell.stock(cytosol, name, U) for name in (
        "ldha_mrna", "ldha_ribosomes", "ldha_chains_for_a4", "active_ldh_a4",
    )
)
production = tr.Translation(message=message, free=tr.free, engaged=engaged,
                            product=chains).named("translate_ldha")
assembly = HomotetramerAssembly(chains=chains, active=active)
exchange = HomotetramerExchange(active=active, pyr=pyruvate, lac=lactate, oxidized=nad, reduced=nadh)
parts: tuple[Component, ...] = (
    production, assembly, exchange,
    # l03_ldh3 also draws these chains for the A2B2 tetramer.
    Access(pool=chains).named("ldha_chain_assembly_access"),
    degradation(active, 0.05 / T, source="Retire all four chains with LDH-4 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U, chains: 0 * U, active: 0 * U}
