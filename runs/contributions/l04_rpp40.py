"""Partition exchangeable RPP40 between the two nuclear ribonucleases.

R03 CPX-2876 Description (inferred) and human HEK293T precursor data
(doi:10.1038/s41467-025-60471-4) support shared RPP40 dependence of ITS1
processing and tRNA leader removal. Treat one RPP40 and a complete set of
remaining partners including catalytic RNA as one active unit. This is
effective accounting, not a literal reading of the (0) roster. Assume
reversible assembly with stable partner cohorts and retirement only
after subunit release. Only free RPP40 is supplied and lost.

Use the existing nuclear RNase P stock and leader-removal reaction unchanged.
Track an exchangeable MRP cohort acting on the same post-A1 pool under
l05_rrp1's existing shared ceiling. This is incremental capacity. Basal and
RRP1-assisted routes still absorb background nuclease availability, so
removing this cohort cannot simulate total MRP deficiency. Each separation
returns the processome and releases the two existing coding-region stocks.
No new ribosomal coding material enters the model.

Choose synthetic association and release on a 1 T scale. Each partner
cohort starts half assembled at 1 U free RPP40, initially balancing both
assembly reactions. Renewal is tenfold slower. At 1 U assembled MRP,
assume 0.25/T extra turnover, half the default RRP1 contribution.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import l05_processome as ss, l07_pol3 as pol3
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SubunitAccess(Component):
    source = "CPX-2876. Assume proportional allocation of RPP40 during competing assembly."
    free: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)


class RibonucleaseAssembly(Component):
    source = "PMID 40413743. Partner and RPP40 turnover within intact particles omitted."
    free: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    assemble = cycle(
        rate=association * free * partners,
        per_cycle=[spend(1, free), spend(1, partners), form(1, active)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociation * active,
        per_cycle=[spend(1, active), form(1, free), form(1, partners)],
        publish_extent=True,
    )


class MRPSeparation(Component):
    source = "CPX-2876 Description. Pool ITS1 incision and recovery of the post-A1 machinery."
    enzyme: Stock = reads_amount(U)
    post: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * T), nonnegative=True)
    separate = cycle(
        rate=activity * enzyme * post,
        per_cycle=[spend(1, post), form(1, available), form(1, immature), form(1, remainder)],
        publish_extent=True,
    )


free = cell.stock(nucleus, "free_rpp40", U)
p_partners = cell.stock(nucleus, "rnase_p_without_rpp40", U)
mrp_partners = cell.stock(nucleus, "mrp_without_rpp40", U)
mrp = cell.stock(nucleus, "active_rnase_mrp", U)
p_assembly = RibonucleaseAssembly(free=free, partners=p_partners, active=pol3.rnase_p).named("rnase_p")
mrp_assembly = RibonucleaseAssembly(free=free, partners=mrp_partners, active=mrp).named("rnase_mrp")
processing = MRPSeparation(
    enzyme=mrp, post=ss.post, available=ss.available, immature=ss.immature, remainder=ss.remainder,
)
parts: tuple[Component, ...] = (
    SubunitAccess(free=free), p_assembly, mrp_assembly, processing,
    synthesis(free, 0.1 * U / T, source="Assumed synthesis and nuclear arrival of RPP40."),
    degradation(free, 0.1 / T, source="Assumed slow retirement of free RPP40."),
)
start: dict[Stock, Quantity] = {free: 1 * U, p_partners: 1 * U, mrp_partners: 1 * U, mrp: 1 * U}
