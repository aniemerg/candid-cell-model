"""Q99578 RHEA:19669. PMID 21957239 and PMC7170531 support
RIT2-dependent DAT internalization and surface complex dissociation
during PKC signaling. Restrict to an optional PKC-permissive neuronal
episode. Model GTP-bound RIT2 as competent and couple hydrolysis to
release as a hypothesis. No direct PKC target assigned.

Connect the existing NR4A2 message to dopamine clearance. Compare
DRD1 ligand availability and cytosolic COMT substrate. DAT transports
one dopamine with two sodium and one chloride under inward drive
(doi:10.1152/physrev.00001.2024). Count bound DAT in both protein
balances, and bound GDP or GTP in nucleotide totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l01_adcy5 import ligand
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l07_nr4a2 import message
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c, sodium_in, sodium_out
from runs.contributions.l11_vmat1 import cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class RitTraffic(Component):
    source = (
        "Assume 1 T message export including maturation and 2 T delivery "
        "or recycling. Keep RIT2 total fixed. Lump exchange machinery "
        "into 1/T GDP displacement at unit GTP. Assume hydrolysis after "
        "1 T free or bound. Buffer protons, water and Mg."
    )
    nuclear: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    export = parameter(1 / T, nonnegative=True)
    delivery = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    transit = flow(source=nuclear, target=template, rate=export * nuclear)
    insert = flow(source=internal, target=surface, rate=delivery * internal)
    load = cycle(rate=exchange * resting * donor,
                 per_cycle=[move(1, resting, active), move(1, donor, product)])
    reset = cycle(rate=hydrolysis * active, per_cycle=[move(1, active, resting), form(1, pi)])
    bind = cycle(rate=binding * active * surface,
                 per_cycle=[spend(1, surface), move(1, active, bound)])
    uptake = cycle(rate=hydrolysis * bound,
                   per_cycle=[move(1, bound, resting), form(1, internal), form(1, pi)],
                   publish_extent=True)


class DatUptake(Component):
    source = (
        "Borrow NET 3 U ion scales and 1/T turnover. Assume 1 U "
        "dopamine midpoint, two independent sodium encounters and "
        "unchanged activity while surface-bound to RIT2."
    )
    surface: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _na = no / (3 * U + no)
    _capacity = turnover * (surface + bound) * _na * _na * co / (3 * U + co)
    recover = cycle(rate=_capacity * external / (1 * U + external),
                    per_cycle=[move(1, external, internal), move(2, no, ni), move(1, co, ci)],
                    publish_extent=True)


template, inactive, engaged, internal, surface, resting, active, bound = (
    cell.stock(cytosol, name, U) for name in (
        "slc6a3_mrna", "slc6a3_inactive_rna", "slc6a3_ribosomes", "internal_dat",
        "surface_dat", "rit2_gdp", "rit2_gtp", "surface_dat_rit2_gtp",
    )
)
route = RitTraffic(nuclear=message, template=template, internal=internal, surface=surface,
                   resting=resting, active=active, bound=bound, donor=gtp, product=gdp, pi=phosphate_c)
transport = DatUptake(surface=surface, bound=bound, external=ligand, internal=cargo,
                      ni=sodium_in, no=sodium_out, ci=chloride_in, co=chloride_out)
parts: tuple[Component, ...] = (
    route, transport,
    tr.MessageDecay(message=template, inactive=inactive).named("slc6a3_decay"),
    tr.Translation(message=template, free=tr.free, engaged=engaged,
                   product=internal).named("slc6a3_translation"),
    Access(pool=internal).named("internal_dat_access"),
    Access(pool=active).named("rit2_access"),
    Access(pool=ligand).named("external_dopamine_access"),
    degradation(internal, 0.1 / T, source="Assume internal DAT mean lifetime 10 T."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (template, inactive, engaged, internal, surface, resting, active, bound)
}
