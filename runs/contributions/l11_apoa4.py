"""Compare apoB48 particle counts and exported lipid at fixed MTP.

Each expanded particle contains one apoB48, one apoA-IV equivalent
and two representative PC/TAG allotments. Count loaded also in
SAR1B-GTP, SURF4 and coat totals. On secretion track the extra
allotment and apoA-IV as an exported tracer, without inferring their
partition after extracellular exchange or receptor uptake.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l11_sar1b as exit_route
from runs.contributions.l04_apob import lipid
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ParticleExpansion(Component):
    source = (
        "P06727 PMID 16338933 IPEC-1 enterocytes, apoA-IV and "
        "larger triglyceride-rich particles. Borrow direction only. "
        "Assume one additional MTP allotment per expanded ER particle "
        "at 1/T at unit inputs. Share SAR1B activation and use existing "
        "SURF4 loading, coat release, transit and secretion scales "
        "without assuming size-dependent coat stoichiometry."
    )
    protein: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    extra: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    outbound: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    tracer: Stock = reads_amount(U)
    addition = parameter(1 / (U * U * T), nonnegative=True)
    expand = cycle(rate=addition * protein * base * extra,
                   per_cycle=[move(1, base, large), spend(1, protein), spend(1, extra)])
    load = cycle(rate=exit_route.route.capture * switch * site * large * coat,
                 per_cycle=[move(1, large, loaded), spend(1, switch), spend(1, site), spend(1, coat)])
    release = cycle(rate=exit_route.route.hydrolysis * loaded,
                    per_cycle=[move(1, loaded, outbound), form(1, resting), form(1, pi),
                               form(1, site), form(1, coat)])
    transit = flow(source=outbound, target=golgi, rate=exit_route.route.transit * outbound)
    secrete = cycle(rate=exit_route.delivery.dispatch * golgi,
                    per_cycle=[move(1, golgi, outside), form(1, tracer)], publish_extent=True)


protein, large, loaded, outbound, golgi, tracer = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_apoa4", "er_expanded_apob48", "expanded_apob48_sar1b_copii", "outbound_expanded_apob48",
    "golgi_expanded_apob48", "exported_apoa4_extra_lipid"))
parts: tuple[Component, ...] = (
    Access(pool=lipid).named("apob48_lipid_allocation"),
    Access(pool=exit_route.particle).named("apob48_expansion_or_export"),
    Access(pool=exit_route.active).named("sar1b_particle_access"),
    ParticleExpansion(protein=protein, base=exit_route.particle, extra=lipid, large=large,
                      switch=exit_route.active, site=exit_route.site, coat=exit_route.free, loaded=loaded,
                      outbound=outbound, resting=exit_route.resting, pi=exit_route.phosphate_c,
                      golgi=golgi, outside=exit_route.outside, tracer=tracer),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
