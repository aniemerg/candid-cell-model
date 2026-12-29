"""For an EMC-compatible surface cargo pulse disable lumped handoff in
l06_srp68 and direct completion in l11_lat2. With receptor supplied, vary
tail-anchor competition. Each ternary particle retains SRP, receptor,
two cycling nucleotides, SRPRB-bound GTP and one ribosome. EMC takes only the ribosome and chain.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_emc import available as emc
from runs.contributions.l06_srp68 import available, bound, docked
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AnchorTransfer(Component):
    source = (
        "Reactome 99 R-HSA-9986695, PMID 36764302. Consider the retained "
        "signal-anchor class only. Reactome 99 R-HSA-9988084, PMID 34020957: "
        "SRP54-GTP engages SRPRA on the SRPRA:SRPRB heterodimer. Track "
        "one receptor GTP on SRPRA, retaining the structural SRPRB nucleotide. "
        "Assume reversible loading with 1 U dissociation scale, then "
        "charge both hydrolyses at productive handoff. "
        "Other nucleotide states buffered. Assume 1 T for docking at unit "
        "receptor and GTP and 1 T for handoff at unit free EMC. Insertion "
        "matches l02_emc (1/T). Existing SRP handoff remains an alternative "
        "for mixed cohorts, with a shared illustrative 4/T ceiling."
    )
    captured: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    srp: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    insertase: Stock = reads_amount(U)
    inserting: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(captured, capacity=ceiling * captured, grant=proportional)
    receptor_access = share(receptor, capacity=ceiling * receptor, grant=proportional)
    primed_access = share(primed, capacity=ceiling * primed, grant=proportional)
    loading = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    handoff = parameter(1 / (U * T), nonnegative=True)
    insertion = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=loading * receptor * donor,
                 per_cycle=[move(1, receptor, primed), spend(1, donor)])
    unbind = cycle(rate=release * primed,
                   per_cycle=[move(1, primed, receptor), form(1, donor)])
    load = cycle(rate=docking * captured * primed,
                 per_cycle=[move(1, captured, loaded), spend(1, primed)], publish_extent=True)
    transfer = cycle(rate=handoff * loaded * insertase,
                     per_cycle=[move(1, loaded, inserting), spend(1, insertase), form(1, srp),
                                form(1, receptor), form(2, spent), form(2, pi)], publish_extent=True)
    insert = cycle(rate=insertion * inserting,
                   per_cycle=[move(1, inserting, delivered), form(1, insertase)])


receptor = cell.stock(cytosol, "er_srp_receptor_available", U)
primed = cell.stock(cytosol, "er_srp_receptor_gtp", U)
loaded = cell.stock(cytosol, "srp_receptor_anchor_80s_two_gtp", U)
inserting = cell.stock(cytosol, "emc_surface_anchor_80s", U)
targeting = AnchorTransfer(captured=bound, receptor=receptor, primed=primed, loaded=loaded, srp=available,
                           donor=gtp, spent=gdp, pi=phosphate_c, insertase=emc,
                           inserting=inserting, delivered=docked)


class ReceptorAssembly(Component):
    source = (
        "P08240 and PMID 10859309 support alpha association with nucleotide-bound "
        "beta. Treat assembled SRPRB as GTP-bound throughout, "
        "separate from GTP on SRPRA and SRP54. Assume reversible association "
        "only outside targeting, unit capture at 1 U partners and 4 T mean "
        "residence, with the same 2/T access limit as free heterodimer."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    alpha_access = share(alpha, capacity=ceiling * alpha, grant=proportional)
    beta_access = share(beta, capacity=ceiling * beta, grant=proportional)
    attach = cycle(rate=binding * alpha * beta,
                   per_cycle=[move(1, alpha, pair), spend(1, beta)], publish_extent=True)
    detach = cycle(rate=release * pair,
                   per_cycle=[move(1, pair, alpha), form(1, beta)])


class BetaExchange(Component):
    source = (
        "CPX-630, PMID 10859309 and SR beta-GTP:alpha structure PMID "
        "12654246. Select GTP-bound beta for assembly. Assume effective "
        "GDP exchange at 1/T with unit GTP and slow free-beta hydrolysis "
        "at 0.25/T, matching receptor dissociation. No beta hydrolysis "
        "charge per transfer. Each beta in a receptor retains one GTP "
        "in addition to the SRPRA and SRP54 nucleotides. Bound nucleotide "
        "leaves with retiring protein. No hepatocyte copy or hour mapping."
    )
    idle: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    reload = cycle(rate=exchange * idle * donor,
                   per_cycle=[move(1, idle, ready), move(1, donor, displaced)], publish_extent=True)
    reset = cycle(rate=hydrolysis * ready, per_cycle=[move(1, ready, idle), form(1, pi)])


idle = cell.stock(cytosol, "er_srprb_gdp", U)
# Vary SRPRA at fixed SRPRB. Each receptor state retains both subunits.
# Existing intact receptor pulses still enter directly through start.
alpha = cell.stock(cytosol, "available_srpra", U)
beta = cell.stock(cytosol, "er_nucleotide_bound_srprb", U)
assembly = ReceptorAssembly(alpha=alpha, beta=beta, pair=receptor)
switch = BetaExchange(idle=idle, ready=beta, donor=gtp, displaced=gdp, pi=phosphate_c)
loss = degradation(receptor, 0.05 / T, source="Assume 20 T lifetime and joint loss of idle pair.")
turnover = tuple(
    part for stock in (alpha, beta) for part in (
        synthesis(stock, 0 * U / T, source="Optional free subunit pulse."),
        degradation(stock, 0.05 / T, source="Borrow 20 T lifetime from idle receptor."),
    )
)
parts: tuple[Component, ...] = (targeting, assembly, switch, loss, *turnover)
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, primed, loaded, inserting, alpha, beta, idle)}
