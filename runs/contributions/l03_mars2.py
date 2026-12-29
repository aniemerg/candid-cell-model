"""Q96GW9 RHEA:13481. PMID 15274629 studied purified mature human
monomer and compared native and transcribed bovine mitochondrial RNA.
18 micromolar Met and 85 micromolar ATP refer to activation. Use
them as half-response proxies for an additional unmodified cohort.
PMC4239624 supports partition of Met-tRNA between elongation and
MTFMT-dependent initiation. Formylation of Met is distinct from
the existing ALKBH1 formylcytidine modification.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_alkbh1 import mars2, met, charged
from runs.contributions.l02_mthfd2l import formyl
from runs.contributions.l09_dmgdh import thf
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MetInitiation(Component):
    source = (
        "Assume 100 micromolar/U for Met and ATP locally. Choose a "
        "0.2/T dilute charging hazard at unit enzyme and saturating "
        "small substrates. Use a 1/T formylation hazard at unit "
        "partners. Treat both RNA cohorts as eligible. Buffer protons. "
        "Cap competing requests at twice the unit encounter scale."
    )
    synthetase: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    native: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    km = parameter(0.18 * U, nonnegative=True)
    ka = parameter(0.85 * U, nonnegative=True)
    activity = parameter(0.2 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    amino_access = share(amino, capacity=limit * amino, grant=proportional)
    routes = share(native, capacity=limit * native, grant=proportional)
    folate = share(donor, capacity=limit * donor, grant=proportional)
    charge = cycle(
        rate=activity * synthetase * bare * amino / (km + amino) * atp / (ka + atp),
        per_cycle=[spend(1, bare), spend(1, amino), spend(1, atp),
                   form(1, loaded), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )
    initiate_bare = cycle(
        rate=transfer * enzyme * donor * loaded,
        per_cycle=[spend(1, loaded), spend(1, donor), form(1, first), form(1, spent)],
        publish_extent=True,
    )
    initiate_native = cycle(
        rate=transfer * enzyme * donor * native,
        per_cycle=[spend(1, native), spend(1, donor), form(1, second), form(1, spent)],
        publish_extent=True,
    )


bare, loaded, active, first, second = (
    cell.stock(matrix, name, U) for name in (
        "mt_met_unmodified", "charged_mt_met_unmodified", "active_mtfmt",
        "fmet_trna_unmodified", "fmet_trna_f5c",
    )
)
route = MetInitiation(synthetase=mars2, amino=met, bare=bare, loaded=loaded, native=charged,
                      atp=atp_m, amp=amp, ppi=ppi, enzyme=active, donor=formyl,
                      spent=thf, first=first, second=second)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Balance unit MTFMT import."),
    degradation(active, 0.05 / T, source="Borrow MARS2 mean lifetime 20 T."),
)
# At fixed f5C cohort compare MTHFD2L input and elongation. Sum
# bare + loaded + first for the added RNA. Each fMet releases one THF.
start: dict[Stock, Quantity] = {bare: 0 * U, loaded: 0 * U, active: 1 * U, first: 0 * U, second: 0 * U}
