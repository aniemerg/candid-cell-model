"""Optional receptor cycling with a finite beta-gamma pool shared with Go.

R03 P07550 136240 (IEA), 136316 (endocytosis, IDA). doi:10.1038/nature10361
resolves one agonist-bound receptor with a nucleotide-free Gs heterotrimer.
PMID 20733053 supports endosomal return dependent on SNX27. Pool sorting
and reinsertion. Count active receptor only on the surface and assume
sustained ligand availability. No individual beta or gamma isoform claim.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdrenergicExchange(Component):
    source = (
        "Assume one common accessible beta-gamma pool. Approximate nucleotide "
        "exchange as rapid receptor turnover with no resolved empty state. "
        "Borrow the l11_gnao1 unit-input binding, exchange and hydrolysis "
        "rates. Assume receptor entry and recycling each half as fast as "
        "GTP turnover. Follow closed structural cohorts over this pulse."
    )
    surface: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    beta_gamma: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    entry = parameter(0.5 / T, nonnegative=True)
    recycling = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(beta_gamma, capacity=ceiling * beta_gamma, grant=proportional)
    binding = parameter(2 / (U * T), nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    internalize = flow(source=surface, target=internal, rate=entry * surface)
    return_to_surface = flow(source=internal, target=surface, rate=recycling * internal)
    assemble = cycle(
        rate=binding * resting * beta_gamma,
        per_cycle=[spend(1, resting), spend(1, beta_gamma), form(1, trimer)],
    )
    exchange = cycle(
        rate=activation * surface * trimer * donor,
        per_cycle=[spend(1, trimer), spend(1, donor), form(1, active),
                   form(1, released), form(1, beta_gamma)],
        publish_extent=True,
    )
    hydrolyze = cycle(
        rate=turnover * active,
        per_cycle=[spend(1, active), form(1, resting), form(1, phosphate)],
    )


surface = cell.stock(cytosol, "adrb2_surface", U)
internal = cell.stock(cytosol, "adrb2_endosome", U)
resting = cell.stock(cytosol, "gas_gdp", U)
trimer = cell.stock(cytosol, "gs_heterotrimer", U)
active = cell.stock(cytosol, "gas_gtp", U)
signal = AdrenergicExchange(
    surface=surface, internal=internal, beta_gamma=partner, resting=resting,
    trimer=trimer, active=active, donor=gtp, released=gdp, phosphate=phosphate_c,
)
parts: tuple[Component, ...] = (signal,)
# Supply Gs resting, Go resting and partner for competition. Include
# both trimers in the shared beta-gamma balance. No extra alpha by default.
start: dict[Stock, Quantity] = {
    surface: 1 * U, internal: 0 * U, resting: 0 * U, trimer: 0 * U, active: 0 * U,
}
