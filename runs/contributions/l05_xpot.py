"""Reactome R-HSA-6785478. PMID 9660920 supports RanGTP-dependent
XPOT binding and rate-limiting export in Xenopus oocytes. Assume
other folding requirements met for the tracked cohort.
Use one XPOT and one precharged Ran per cargo. At 1 U partners use
1/T capture and transit (R-HSA-6783483). PMID 9019411 supports
SUMO-RanGAP1 at the pore. Borrow l08_ran_fusion hydrolysis kinetics
where a modified envelope pool is present. Allow 0.05/T background
for slow hydrolysis without this pool. Fold RanBP-assisted breakup
(PMC2892370) and XPOT return into release. Buffer water.

Assign an illustrative 2% of arriving molecules to initiator tRNA
awaiting KEOPS, retaining other species in bulk. This split represents
input composition, not template conversion or XPOT selectivity.

Human-GEM MAR05149 and P23381 charging already use l06_wars1.empty.
Route a fraction of remaining arrivals there before ternary capture.
Human profiling (PMC10791582) motivates distinct anticodon pools.
Use a replaceable 2% Trp share of noninitiators, comparable to one
of roughly fifty decoding classes under a uniform approximation.
No abundance measurement or reclassification of exported RNA."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions.l05_tsen import eligible as extended
from runs.contributions.l05_keops import substrate
from runs.contributions.l06_wars1 import empty as trp_acceptor
from runs.contributions.l08_ran_fusion import ran as ran_gdp, gap
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c


class ExportinT(Component):
    source = __doc__
    receptor: Stock = reads_amount(U)
    ran_gtp: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    ran_gdp: Stock = reads_amount(U)
    arrivals: Stock = reads_amount(U)
    trp: Stock = reads_amount(U)
    bulk: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    basal = parameter(0.05 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    sorting = parameter(1 / T, nonnegative=True)
    fraction = parameter(0.02, within=(0, 1))
    trp_share = parameter(0.02, within=(0, 1))
    access = share(arrivals, capacity=sorting * arrivals, grant=proportional)
    load = cycle(rate=binding * extended * receptor * ran_gtp,
                 per_cycle=[spend(1, extended), spend(1, receptor), spend(1, ran_gtp),
                            form(1, bound)])
    cross = flow(source=bound, target=docked, rate=transit * bound, publish_total=True)
    deliver = cycle(rate=(basal + hydrolysis * gap) * docked,
                    per_cycle=[spend(1, docked), form(1, receptor), form(1, ran_gdp),
                               form(1, phosphate), form(1, arrivals)], publish_extent=True)
    initiator = flow(source=arrivals, target=substrate, rate=sorting * fraction * arrivals)
    _other = sorting * (1 - fraction) * arrivals
    tryptophan = flow(source=arrivals, target=trp, rate=trp_share * _other, publish_total=True)
    remainder = flow(source=arrivals, target=bulk, rate=(1 - trp_share) * _other)


receptor = cell.stock(nucleus, "free_xpot", U)
ran_gtp = cell.stock(nucleus, "ran_gtp", U)
bound = cell.stock(nucleus, "xpot_ran_gtp_trna", U)
docked = cell.stock(cytosol, "xpot_ran_gtp_trna", U)
arrivals = cell.stock(cytosol, "trna_xpot_arrivals", U)
bulk = cell.stock(cytosol, "exported_other_noninitiator_trna", U)
reaction = ExportinT(
    receptor=receptor,
    ran_gtp=ran_gtp,
    bound=bound,
    docked=docked,
    gap=gap,
    ran_gdp=ran_gdp,
    arrivals=arrivals,
    bulk=bulk,
    trp=trp_acceptor,
    extended=extended,
    substrate=substrate,
    phosphate=phosphate_c,
)
parts: tuple[Component, ...] = (
    reaction,
    # Every nuclear export route in the cell spends this one precharged Ran
    # pool: XPOT here, CRM1 cargo in l08_cby1, PHAX snRNA, snurportin 1
    # return, MITF exit, ERF, the 60S routes and now the atypical MAPKs.
    # Every importin arrival spends it too (l08_kpna1, l08_kpna6, l05_utp3,
    # l11_rb1_import, l11_gli3_import). It carried no allocation policy, so
    # those simultaneous draws were unbounded. The owner holds the single
    # ceiling for it.
    Access(pool=ran_gtp).named("nuclear_ran_gtp_access"),
)
start: dict[Stock, Quantity] = {
    receptor: 1 * U,
    ran_gtp: 1 * U,
    bound: 0 * U,
    docked: 0 * U,
    arrivals: 0 * U,
    bulk: 0 * U,
}
