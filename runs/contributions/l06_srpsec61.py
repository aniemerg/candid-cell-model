"""Select SEC61-compatible anchors by disabling EMC transfer and lumped
handoffs for the shared SRP pulse. Limit leucine to delay translocon reuse.
Released SRP and receptor can load the next particle even while SEC61 is
occupied. Each completed chain returns exactly one ribosome and one site.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_srp68 import available
from runs.contributions.l06_srpemc import loaded, receptor
from runs.contributions.l10_cyclase import gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_copii import er
from runs.contributions.l11_lat2 import leucine
from runs.contributions.translation import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Sec61Transfer(Component):
    source = (
        "Reactome 99 R-HSA-9988089, PMID 36764302. Model anchors passing "
        "EMC inspection without retention. The shared particle already "
        "contains two GTP, hydrolysed upon committed handoff. Transfer "
        "coefficients select compatible cohorts, not stochastic competition "
        "for a single anchor. Match l06_srpemc 1 T transfer at unit sites "
        "and l06_srp68 one limiting leucine per completion. Assume two "
        "unit requests/T available. Use separate sites from the implicit "
        "multipass background, reusable only after chain release."
    )
    particle: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    srp: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(particle, capacity=ceiling * particle, grant=proportional)
    sites = share(site, capacity=ceiling * site, grant=proportional)
    transfer = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    commit = cycle(rate=transfer * particle * site,
                   per_cycle=[move(1, particle, occupied), spend(1, site), form(1, srp),
                              form(1, receptor), form(2, gdp), form(2, pi)], publish_extent=True)
    finish = cycle(rate=completion * occupied * amino,
                   per_cycle=[move(1, occupied, ribosome), form(1, site),
                              spend(1, amino), form(1, cargo)], publish_extent=True)


site = cell.stock(cytosol, "sec61_trap_surface_cargo_sites", U)
bound = cell.stock(cytosol, "sec61_trap_surface_cargo_80s", U)
entry = Sec61Transfer(particle=loaded, site=site, occupied=bound, srp=available,
                      receptor=receptor, gdp=gdp, pi=phosphate_c, amino=leucine,
                      ribosome=free, cargo=er)
supply = synthesis(site, 0 * U / T, source="Optional intact SEC61-TRAP pulse.")
loss = degradation(site, 0.05 / T, source="Assume free translocon lifetime 20 T.")
parts: tuple[Component, ...] = (entry, supply, loss)
start: dict[Stock, Quantity] = {site: 0 * U, bound: 0 * U}
