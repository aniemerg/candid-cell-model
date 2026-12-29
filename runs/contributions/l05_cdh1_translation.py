"""Reactome R-HSA-9768618, Hep-2 CDH1 repression (PMID 25875782).
Only the free template can initiate. Capture by either loaded AGO2
cohort leaves earlier commitments intact. Borrow the cellular translation
and basal decay scales (1/T completion and 0.25/T shortening). Count one
ER-targeted nascent chain per completion. Assume efficient targeting.
Signal cleavage and glycan processing precede CANX, CK2 and catenin
capture in the downstream route (precursor context PMID 22375065). Limit
combined precursor capture to two encounters per T as for beta-catenin.

R-HSA-72672 and in vitro initiation studies PMID 15601822 and
17242201. Each free equivalent supplies one committed small subunit
and releases its reserved 60S into the shared unpaired pool. Thus the
40S balance counts scanning plus joined, while the 60S balance counts
spare plus joined. Assume rapid start recognition and eIF2 release.
Resolve eIF5B-GTP joining before hydrolytic release. Borrow the
1/T completion scale, 2/T joining at unit partners and 2/T large
subunit access. No explicit eIF1A or nucleotide-exchange delay.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from cellmodel import cycle, form, spend
from runs.contributions.l05_processome import spare
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.protein_turnover import synthesis, degradation
from runs.contributions import translation as tr
from runs.contributions.l05_mir10b import message, inactive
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
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    association = parameter(2 / (U * U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(large, capacity=ceiling * large, grant=proportional)
    factor_access = share(factor, capacity=ceiling * factor, grant=proportional)
    initiate = cycle(rate=loading * template * free,
                     per_cycle=[spend(1, free), form(1, small), form(1, large)])
    join = cycle(rate=association * factor * small * large * nucleotide,
                 per_cycle=[spend(1, small), spend(1, large), spend(1, factor),
                            spend(1, nucleotide), form(1, joined)], publish_extent=True)
    release = cycle(rate=hydrolysis * joined,
                    per_cycle=[spend(1, joined), form(1, factor), form(1, engaged),
                               form(1, gdp), form(1, pi)])
    complete = cycle(rate=turnover * engaged,
                     per_cycle=[spend(1, engaged), form(1, free), form(1, product)],
                     publish_extent=True)


small = cell.stock(cytosol, "cdh1_48s", U)
factor = cell.stock(cytosol, "free_eif5b", U)
joined = cell.stock(cytosol, "cdh1_80s_eif5b_gtp", U)
engaged = cell.stock(cytosol, "cdh1_ribosomes", U)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("cdh1_decay"),
    CadherinInitiation(template=message, free=tr.free, small=small, large=spare,
                       factor=factor, nucleotide=gtp, joined=joined, engaged=engaged,
                       gdp=gdp, pi=phosphate_c, product=nascent).named("cdh1_translation"),
    synthesis(factor, 0.1 * U / T, source="Assume supply balancing 1 U free eIF5B."),
    degradation(factor, 0.1 / T, source="Assumed 10 T free factor lifetime."),
    CadherinAccess(precursor=precursor),
)
start: dict[Stock, Quantity] = {engaged: 0 * U, small: 0 * U, joined: 0 * U, factor: 1 * U}
