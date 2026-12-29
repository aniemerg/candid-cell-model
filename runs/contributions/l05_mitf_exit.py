"""R-HSA-9824999 PMID 30150413. ERK2 primes S73 for GSK3B at
S69, enabling nuclear export. Use one tracked chain per MITF-M
dimer, as for C-terminal marking, and assume mutually exclusive
cohorts. Test short-term localization before reimport or turnover.
Retain PMEL competence of both nuclear species to isolate export.

At equal nuclear ERK compare XPO1 use and PMEL transcription across
FRAT1-driven GSK3B export. Count bound sites with the appropriate
dimer. Count one Ran and XPO1 while in transit, then pass both to
the existing hydrolysis route. Each phosphorylation costs one ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l05_mitf as m, l05_mitf_gsk as mark, l08_cby1 as pore
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dusp1 import marked as erk
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class MitfExit(Component):
    source = "Borrow Chibby complex formation and RanBP2 stripping rates with a single receptor per cargo."
    cargo: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    ranbp2: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    # R-HSA-9824979. Account for the nuclear ternary complex before
    # pore passage. Assume one Ran-GTP and one XPO1 return together
    # on abort without hydrolysis. Compare PMEL and NMD3 access as
    # nuclear dwell increases from the illustrative 0.5 T mean.
    passage = parameter(1.5 / T, nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=pore.route.transit * cargo * receptor * ran,
                 per_cycle=[move(1, cargo, bound), spend(1, receptor), spend(1, ran)])
    unbind = cycle(rate=off * bound, per_cycle=[move(1, bound, cargo), form(1, receptor), form(1, ran)])
    transit = flow(source=bound, target=arrived, rate=passage * bound, publish_total=True)
    strip = cycle(rate=pore.route.stripping * ranbp2 * arrived,
                  per_cycle=[move(1, arrived, outside), form(1, stripped)], publish_extent=True)


primed, dual, first, second = (cell.stock(nucleus, name, U) for name in (
    "mitf_m_p73", "mitf_m_p73_p69", "pmel_mitf_p73", "pmel_mitf_p73_p69",
))
bound = cell.stock(nucleus, "xpo1_ran_mitf_p73_p69", U)
arrived = cell.stock(cytosol, "xpo1_ran_mitf_p73_p69", U)
outside = cell.stock(cytosol, "mitf_m_p73_p69", U)
parts: tuple[Component, ...] = (
    *(rule for enzyme, before, after, site, label in (
        (erk, m.free, primed, first, "s73"), (mark.kinase, primed, dual, second, "s69"),
    ) for rule in (
        mark.MitfKinase(enzyme=enzyme, before=before, after=after, atp=mark.atp_c,
                        adp=mark.adp_c).named("mitf_mark_" + label),
        Access(pool=after).named("mitf_access_" + label),
        m.PmelBinding(factor=after, vacant=m.vacant, bound=site).named("pmel_bind_" + label),
        m.PmelOutput(bound=site, opened=m.ac.opened, closed=m.ac.closed, productive=m.ac.productive,
                     actb=m.tx.actb_available, aldh2=m.tx.aldh2_available, rna=m.rna).named("pmel_tx_" + label),
    )),
    MitfExit(bound=bound, cargo=dual, receptor=pore.xpo1, ran=pore.ran_gtp, arrived=arrived, ranbp2=pore.ranbp2,
             stripped=pore.stripped, outside=outside),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bound, primed, dual, first, second, arrived, outside)}
