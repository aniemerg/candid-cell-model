"""Compare initiation and AP1B use at variable AP2 availability.

Count two AP2 tetramers and two PIP2 in each seed. During maturation
one AP2-lipid pair becomes available again. The other pair, one
clathrin unit and EPN3 enter the shared AAK1-competent pit cohort.
Compare PIP2 available to PLC and EPN3-first assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l09_epsin_egfr import competent
from runs.contributions.l11_epn3 import free as epsin
from runs.contributions.l11_gapvd1 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApTwoSeed(Component):
    source = (
        "R-HSA-8871196. PMC3413093 single-pit fluorescence supports "
        "frequent initial arrival of two AP2 per clathrin triskelion. "
        "Treat one exchangeable lattice unit as one triskelion here. "
        "Assume one PIP2 per tetramer with either alpha chain. Use "
        "reversible nucleation followed by exchange of one adaptor "
        "pair for EPN3. Assume unordered pair association with 0.5/T "
        "at unit reactants. Borrow EPN3 1 T unit encounter and 2 T "
        "residence, sharing above two pools/T. Use existing assembled "
        "pools, as hepatocyte totals cannot resolve occupancy."
    )
    adaptor: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    seed: Stock = reads_amount(U)
    epsin: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    sites = share(attached, capacity=limit * attached, grant=proportional)
    exits = share(seed, capacity=limit * seed, grant=proportional)
    available = share(epsin, capacity=limit * epsin, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    association = parameter(0.5 / (U * U * T), nonnegative=True)
    dock = cycle(rate=binding * adaptor * lipid,
                 per_cycle=[move(1, adaptor, attached), spend(1, lipid)])
    leave = cycle(rate=off * attached, per_cycle=[move(1, attached, adaptor), form(1, lipid)])
    nucleate = cycle(rate=association * coat * attached * attached,
                     per_cycle=[move(1, coat, seed), spend(2, attached)], publish_extent=True)
    abort = cycle(rate=off * seed, per_cycle=[move(1, seed, coat), form(2, attached)])
    mature = cycle(rate=binding * seed * epsin,
                   per_cycle=[move(1, seed, ready), spend(1, epsin), form(1, attached)], publish_extent=True)


attached = cell.stock(cytosol, "surface_ap2_pip2", U)
seed = cell.stock(cytosol, "clathrin_double_ap2_seed", U)
parts: tuple[Component, ...] = (
    ApTwoSeed(adaptor=free, lipid=pip2, attached=attached, coat=lattice, seed=seed,
              epsin=epsin, ready=competent),
)
start: dict[Stock, Quantity] = {attached: 0 * U, seed: 0 * U}
