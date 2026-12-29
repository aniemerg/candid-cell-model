"""Conditional neuronal M4-accessible eEF1A2 pool. Count GDP, GTP
and ternary states together. Compete with eEF1A1 for both Asn-tRNA
and Asn-waiting ribosomes. One Pi returns on productive delivery.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, move, parameter, reads_amount
from runs.contributions.l05_his_delivery import HistidineDelivery
from runs.contributions.l06_asn_delivery import waiting
from runs.contributions.l06_nars1 import free, charged
from runs.contributions.l06_queuine import ready
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class M4Exchange(Component):
    source = (
        "PMID 12048193 PC12 association and isolated M4 intracellular "
        "loop stimulation of eEF1A2 GDP release. Extrapolate to a "
        "competent surface fraction, without inferring agonist gating. "
        "Assume fast GTP capture in a single effective step with "
        "1/(U^2 T) as in l10_cyclase. Closed GDP-loaded factor pulse."
    )
    receptor: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    rate_constant = parameter(1 / (U * U * T), nonnegative=True)
    reload = cycle(rate=rate_constant * receptor * inactive * gtp,
                   per_cycle=[move(1, inactive, loaded), move(1, gtp, gdp)], publish_extent=True)


class NeuronalDelivery(HistidineDelivery):
    source = (
        "Q05639. Assume equal Asn-tRNA handling by the two elongation "
        "factors. Borrow 2/(U T) encounters and 0.2/T dissociation "
        "from l06_asn_delivery. Release Asn-tRNA carrier after transfer."
    )


surface, inactive, loaded, bound = (
    cell.stock(cytosol, name, U) for name in (
        "surface_chrm4_exchange_sites", "eef1a2_gdp", "eef1a2_gtp", "eef1a2_gtp_asn_trna",
    )
)
parts: tuple[Component, ...] = (
    M4Exchange(receptor=surface, inactive=inactive, loaded=loaded, gtp=gtp, gdp=gdp),
    NeuronalDelivery(bound=bound, waiting=waiting, free=free, charged=charged,
                     loaded=loaded, inactive=inactive, ready=ready, phosphate=phosphate_c),
    Access(pool=charged).named("charged_asn_access"),
    Access(pool=waiting).named("asn_waiting_access"),
    synthesis(surface, 0 * U / T, source="Optional neuronal surface M4 supply."),
    degradation(surface, 0.05 / T, source="Assume 20 T competent surface lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, inactive, loaded, bound)}
