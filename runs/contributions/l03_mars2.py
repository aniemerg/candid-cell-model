"""Q96GW9 RHEA:13481. PMID 15274629 studied purified mature human
monomer and compared native and transcribed bovine mitochondrial RNA.
18 micromolar Met and 85 micromolar ATP refer to activation. Use
them as half-response proxies for an additional unmodified cohort.
PMC4239624 supports partition of Met-tRNA between elongation and
MTFMT-dependent initiation. R-HSA-5389841 Q96DP5 PMID 21907147.
Assume charged tRNA capture precedes 10-formyl-THF transfer and
that bound sites are protected. This order is a sensitivity assumption. Formylation of Met is distinct from
the existing ALKBH1 formylcytidine modification.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l04_alkbh1 import mars2, met, charged
from runs.contributions.l02_mthfd2l import formyl
from runs.contributions.l09_dmgdh import thf
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l10_exchange import atp_m
from runs.contributions.l09_turnover import Access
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
    bound_bare: Stock = reads_amount(U)
    bound_native: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    km = parameter(0.18 * U, nonnegative=True)
    ka = parameter(0.85 * U, nonnegative=True)
    activity = parameter(0.2 / (U * T), nonnegative=True)
    binding = parameter(2 / (U * T), nonnegative=True)
    transfer = parameter(2 / (U * T), nonnegative=True)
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
    bind_bare = cycle(rate=binding * enzyme * loaded,
                      per_cycle=[spend(1, enzyme), spend(1, loaded), form(1, bound_bare)],
                      publish_extent=True)
    bind_native = cycle(rate=binding * enzyme * native,
                        per_cycle=[spend(1, enzyme), spend(1, native), form(1, bound_native)],
                        publish_extent=True)
    initiate_bare = cycle(
        rate=transfer * donor * bound_bare,
        per_cycle=[spend(1, bound_bare), form(1, enzyme), spend(1, donor), form(1, first), form(1, spent)],
        publish_extent=True,
    )
    initiate_native = cycle(
        rate=transfer * donor * bound_native,
        per_cycle=[spend(1, bound_native), form(1, enzyme), spend(1, donor), form(1, second), form(1, spent)],
        publish_extent=True,
    )


bare, loaded, active, first, second = (
    cell.stock(matrix, name, U) for name in (
        "mt_met_unmodified", "charged_mt_met_unmodified", "active_mtfmt",
        "fmet_trna_unmodified", "fmet_trna_f5c",
    )
)
bound_bare = cell.stock(matrix, "mtfmt_met_trna_unmodified", U)
bound_native = cell.stock(matrix, "mtfmt_met_trna_f5c", U)
route = MetInitiation(synthetase=mars2, amino=met, bare=bare, loaded=loaded, native=charged,
                      atp=atp_m, amp=amp, ppi=ppi, enzyme=active, donor=formyl,
                      spent=thf, first=first, second=second, bound_bare=bound_bare, bound_native=bound_native)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("mtfmt_access"),
    synthesis(active, 0.05 * U / T, source="Balance unit MTFMT import."),
    degradation(active, 0.05 / T, source="Borrow MARS2 mean lifetime 20 T."),
)
# At fixed f5C cohort compare MTHFD2L input and elongation. Sum
# bare + loaded + bound_bare + first for the added RNA. Each fMet releases one THF.
start: dict[Stock, Quantity] = {bound_bare: 0 * U, bound_native: 0 * U, bare: 0 * U, loaded: 0 * U, active: 1 * U, first: 0 * U, second: 0 * U}


# MTFMT (UniProt Q96DP5, RHEA:24380) supplies the matrix pool read by MetInitiation.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "MTFMT", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
