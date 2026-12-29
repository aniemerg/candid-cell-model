"""P07195 RHEA:23444. Cytosolic B4 homotetramer message cohort.

PMID 35646544, pH 7.4, reduction direction: pyruvate Km 42.83 and
NADH Km 48.39 micromolar. Adopt the same illustrative concentration
scale as l03_ldha (53.91 micromolar per U). Preserve the common
buffered LDH-4 equilibrium approximation, independent of isozyme.
Supply B chains separately from the preassembled A3B1 cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_ldha import HomotetramerAssembly
from runs.contributions.l06_ldh4 import lactate, nad, nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class B4Assembly(HomotetramerAssembly):
    source = "Assume 1 T mean residence for four new B chains to yield one LDH-1 tetramer."


class B4Exchange(Component):
    source = (
        "Use the LDH-5 reversible occupancy law with unit lactate "
        "and NAD+ binding scales and the same assumed 2/T turnover. "
        "Compare isoforms at equal active amounts. LDH competes with "
        "MPC for pyruvate and with MCT4 for lactate."
    )
    active: Stock = reads_amount(U)
    pyr: Stock = reads_amount(U)
    lac: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    kp = parameter((42.83 / 53.91) * U, within=(0.001, 1000))
    kh = parameter((48.39 / 53.91) * U, within=(0.001, 1000))
    _products = (lac + oxidized) / (1 * U) + lac * oxidized / (1 * U * U)
    _den = (kp + pyr) * (kh + reduced) + kp * kh * _products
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
        "ldhb_mrna", "ldhb_ribosomes", "ldhb_chains_for_b4", "active_ldh_b4",
    )
)
production = tr.Translation(message=message, free=tr.free, engaged=engaged,
                            product=chains).named("translate_ldhb")
assembly = B4Assembly(chains=chains, active=active)
exchange = B4Exchange(active=active, pyr=pyruvate, lac=lactate, oxidized=nad, reduced=nadh)
parts: tuple[Component, ...] = (
    production, assembly, exchange,
    # l03_ldh3 also draws these chains for the A2B2 tetramer.
    Access(pool=chains).named("ldhb_chain_assembly_access"),
    degradation(active, 0.05 / T, source="Borrow LDH-4 lifetime of 20 T for the whole tetramer."),
)
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U, chains: 0 * U, active: 0 * U}
