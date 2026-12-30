"""Reactome R-HSA-9768618, Hep-2 CDH1 repression (PMID 25875782).
Only the free template can initiate. Capture by either loaded AGO2
cohort leaves earlier commitments intact. Borrow the cellular translation
and basal decay scales (1/T completion and 0.25/T shortening). Count one
ER-targeted nascent chain per completion. Assume efficient targeting
for the unresolved fraction only. For the resolved fraction count
an 80S and one CDH1 in exposed, captured, targeted and inserting.
PMID 24979680 preprolactin experiments support SRP capture before
Sec61. Extrapolate to the signal-bearing CDH1 precursor, borrowing
l06_srp68 capture and l06_srpsec61 transfer rates. Each handoff
returns both partners, with two GTP hydrolyzed. Keep amino acids
buffered as in the original CDH1 cohort. At fixed positive SRP,
receptor and Sec61 supply compare proapelin entry and SPC delivery.
Set resolved to one for fully explicit targeting. Default zero since
the explicit channel, receptor and SRP pools begin empty.
Signal cleavage and glycan processing precede CANX, CK2 and catenin
capture in the downstream route (precursor context PMID 22375065). Limit
combined precursor capture to two encounters per T as for beta-catenin.

R-HSA-72672 and in vitro initiation studies PMID 15601822 and
17242201. Each free equivalent supplies one committed small subunit
and releases its reserved 60S into the shared unpaired pool. Thus the
40S balance includes scanning, small, docked, joined and post. The 60S balance
includes spare, joined and post. R-HSA-72619, PMID 11642363: only bound
eIF2-GTP is hydrolyzed, with eIF5 retained. Use a 1 T scanning delay
at unit eIF5 as for linear MAP1B, buffered initiator tRNA, and 1/T
loading at 1 U ready factor and message. GDP stays on eIF2 for
exchange. The earlier readiness cost covers capacity, not this start.
O60841, PMID 10659855 and 35732735. Reserve eIF5B-GTP on late
48S before 60S arrival. Only joined ribosomes stimulate hydrolysis.
Assume eIF1A ejection with phosphate release, then departure of
GDP-bound eIF5B and rapid GDP dissociation. The reported 1 pmol/min
per microgram in a ribosome-dependent assay is mass-specific activity,
not a cellular rate constant. Use 2/T capture and joining at unit
partners, 2/T hydrolysis and 2/T departure, preserving the previous
1 T mean post-joining delay. Joined stock already includes the enzyme.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from cellmodel import cycle, form, spend
from runs.contributions.l05_exchange import ready, spent
from runs.contributions.l05_processome import spare
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs import expression_sources
from runs.protein_turnover import synthesis, degradation
from runs.contributions import translation as tr
from runs.contributions.l05_mir10b import message, inactive
from runs.contributions import l06_srp68 as srp, l06_srpemc as sr
from runs.contributions.l06_srpsec61 import site
from runs.contributions.l06_cdh1_spc import nascent
from runs.contributions.l06_procdh1 import precursor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadherinAccess(Component):
    source = __doc__
    precursor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)


class CadherinInitiation(Component):
    source = __doc__
    template: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    scanning: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    eif5: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    post: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    targeted: Stock = reads_amount(U)
    inserting: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    idle_srp: Stock = reads_amount(U)
    idle_receptor: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    recognition = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(2 / (U * U * T), nonnegative=True)
    joining = parameter(2 / (U * T), nonnegative=True)
    hydrolysis = parameter(2 / T, nonnegative=True)
    departure = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(large, capacity=ceiling * large, grant=proportional)
    factor_access = share(factor, capacity=ceiling * factor, grant=proportional)
    initiate = cycle(rate=loading * template * free * ready,
                     per_cycle=[spend(1, free), spend(1, ready), form(1, scanning), form(1, large)])
    recognize = cycle(rate=recognition * eif5 * scanning,
                      per_cycle=[spend(1, scanning), form(1, small), form(1, spent), form(1, pi)],
                      publish_extent=True)
    dock = cycle(rate=association * factor * small * nucleotide,
                 per_cycle=[spend(1, small), spend(1, factor), spend(1, nucleotide), form(1, docked)])
    join = cycle(rate=joining * docked * large,
                 per_cycle=[spend(1, docked), spend(1, large), form(1, joined)], publish_extent=True)
    hydrolyze = cycle(rate=hydrolysis * joined,
                      per_cycle=[spend(1, joined), form(1, post), form(1, pi)], publish_extent=True)
    release = cycle(rate=departure * post,
                    per_cycle=[spend(1, post), form(1, factor), form(1, engaged), form(1, gdp)])
    resolved = parameter(0, within=(0, 1))
    selection = share(engaged, capacity=ceiling * engaged, grant=proportional)
    bind_srp = parameter(4 / (U * T), nonnegative=True)
    handoff = parameter(1 / (U * T), nonnegative=True)
    expose = cycle(rate=turnover * resolved * engaged,
                   per_cycle=[spend(1, engaged), form(1, exposed)])
    capture = cycle(rate=bind_srp * exposed * particle,
                    per_cycle=[spend(1, exposed), spend(1, particle), form(1, captured)])
    target = cycle(rate=handoff * captured * receptor,
                   per_cycle=[spend(1, captured), spend(1, receptor), form(1, targeted)])
    insert = cycle(rate=handoff * targeted * channel,
                   per_cycle=[spend(1, targeted), spend(1, channel), form(1, inserting),
                              form(1, idle_srp), form(1, idle_receptor), form(2, gdp), form(2, pi)])
    deliver = cycle(rate=turnover * inserting,
                    per_cycle=[spend(1, inserting), form(1, free), form(1, channel),
                               form(1, product)], publish_extent=True)
    complete = cycle(rate=turnover * (1 - resolved) * engaged,
                     per_cycle=[spend(1, engaged), form(1, free), form(1, product)],
                     publish_extent=True)


scanning = cell.stock(cytosol, "cdh1_48s_eif2_gtp", U)
eif5 = cell.stock(cytosol, "active_eif5", U)
small = cell.stock(cytosol, "cdh1_48s", U)
factor = cell.stock(cytosol, "free_eif5b", U)
docked = cell.stock(cytosol, "cdh1_48s_eif5b_gtp", U)
post = cell.stock(cytosol, "cdh1_80s_eif5b_gdp", U)
joined = cell.stock(cytosol, "cdh1_80s_eif5b_gtp", U)
engaged = cell.stock(cytosol, "cdh1_ribosomes", U)
exposed, captured, targeted, inserting = (
    cell.stock(cytosol, name, U) for name in
    ("cdh1_exposed_80s", "cdh1_srp_80s", "cdh1_srp_receptor_80s", "cdh1_sec61_80s")
)
# EIF5B (UniProt O60841, RHEA:19669) supplies the cytosol pool read by CadherinInitiation.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_eif5b = measured_lifetime("EIF5B", factor)
expression_birth = expression_sources.supply(
    "EIF5B", life_eif5b.arrival, life_eif5b.input(0.1 * U / T, 0.1 / T),
    source='Assume supply balancing 1 U free eIF5B.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("cdh1_decay"),
    CadherinInitiation(template=message, free=tr.free, small=small, large=spare,
                       ready=ready, spent=spent, scanning=scanning, eif5=eif5,
                       docked=docked, post=post,
                       factor=factor, nucleotide=gtp, joined=joined, engaged=engaged,
                       exposed=exposed, captured=captured, targeted=targeted, inserting=inserting,
                       particle=srp.primed, receptor=sr.primed, channel=site,
                       idle_srp=srp.available, idle_receptor=sr.receptor,
                       gdp=gdp, pi=phosphate_c, product=nascent).named("cdh1_translation"),
    synthesis(eif5, 0.1 * U / T, source="Balance 1 U active eIF5."),
    degradation(eif5, 0.1 / T, source="Same illustrative lifetime as eIF5B."),
    *expression_birth.parts,
    life_eif5b.retire(0.1 / T, source="Assumed 10 T free factor lifetime."),
    CadherinAccess(precursor=precursor),
)
start: dict[Stock, Quantity] = {
    exposed: 0 * U, captured: 0 * U, targeted: 0 * U, inserting: 0 * U,
    engaged: 0 * U, small: 0 * U, joined: 0 * U, factor: 1 * U,
    scanning: 0 * U, docked: 0 * U, post: 0 * U, eif5: 1 * U,
}
start.update(expression_birth.start)
parts = (*parts, *life_eif5b.acquisition)
start.update(life_eif5b.start)
