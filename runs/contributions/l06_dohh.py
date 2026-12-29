"""Compare eIF5A2-supported Phe passage with eIF5A1-supported Pro
passage. Only added precursor cohorts pass through this route. Keep
the basal mature supply separate. Count one spermidine per net DHPS
transfer and one oxygen per hydroxylation. No second mature loss.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, move, parameter, reads_amount, spend
from runs.contributions import l10_dhps as d
from runs.contributions.l05_eif5a2 import factor
from runs.contributions.l06_eif5a import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import oxygen
from runs.nuclear_inventory import cell
from runs.expression_inventory import cytosol
from runs.protein_turnover import synthesis, degradation


class SecondIsoformTransfer(d.DeoxyhypusineFormation):
    source = (
        "Q9GZV4 PMID 14622290. Assume the same reversible DHPS "
        "transfer coefficients 1/(U^2 T) as eIF5A1. Share spermidine, "
        "DHPS and diaminopropane. Bound NAD recycled."
    )


class HypusineFormation(Component):
    source = (
        "PMC9117371 and human DOHH peroxo-diiron structure, Structure "
        "2015 S0969212615000805. Count holoenzyme sites with preloaded "
        "iron. Assume permissive reducing equivalents and buffered water. "
        "Borrow unit-input DHPS 1/(U^2 T) dilute coefficient for both "
        "isoforms. No differential substrate preference inferred."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    hydroxylate = cycle(rate=activity * enzyme * substrate * oxygen,
                        per_cycle=[move(1, substrate, product), spend(1, oxygen)], publish_extent=True)


precursor = cell.stock(cytosol, "lysine_eif5a2_precursor", U)
deoxy = cell.stock(cytosol, "deoxyhypusinated_eif5a2", U)
enzyme = cell.stock(cytosol, "active_diiron_dohh", U)
parts: tuple[Component, ...] = (
    SecondIsoformTransfer(enzyme=d.active, lysine=precursor, deoxy=deoxy,
                          donor=d.spermidine, diamine=d.diamine),
    Access(pool=d.diamine).named("dhps_diamine_access"),
    *(rule for s, p, name in ((d.deoxy, active, "eif5a1"), (deoxy, factor, "eif5a2")) for rule in (
        Access(pool=s).named(name + "_deoxy_access"),
        HypusineFormation(enzyme=enzyme, substrate=s, oxygen=oxygen, product=p).named("hydroxylate_" + name),
    )),
    synthesis(enzyme, 0.05 * U / T, source="Assume idle active pool matched to DHPS."),
    degradation(enzyme, 0.05 / T, source="Borrow DHPS 20 T lifetime."),
)
start: dict[Stock, Quantity] = {precursor: 0 * U, deoxy: 0 * U, enzyme: 1 * U}
