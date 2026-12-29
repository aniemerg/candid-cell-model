"""R-HSA-9824598 PMID 10747853 and 12048204. Model one effective
LEF1 footprint among the three promoter elements in melanocytes.
Count one LEF1 and nuclear beta-catenin per activated footprint.
MITF-M can stimulate its own expression through protein recruitment
without an additional DNA site. WNT input is represented by nuclear
beta-catenin availability. No direct WNT ligand effect is imposed.

Compare MITF-M transcription and PMEL output across LEF1 inputs.
Include both occupied states in promoter, LEF1 and CTNNB1 totals.
Only the reinforced state holds an MITF dimer. Assume an additional
basal output weight from this dimer, beyond PAX3-scale activation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_alx3 as locus, l05_foxd3 as pax, l05_mitf as m
from runs.contributions.l09_kdm2a import client
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class LefRecruitment(Component):
    source = "Borrow PAX3 1 T encounter and 2 T residence at unit partners."
    lef: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * lef * beta * site,
                 per_cycle=[move(1, site, occupied), spend(1, lef), spend(1, beta)])
    leave = cycle(rate=off * occupied,
                  per_cycle=[move(1, occupied, site), form(1, lef), form(1, beta)])


lef, occupied, reinforced = (cell.stock(nucleus, name, U) for name in (
    "available_lef1", "mitf_promoter_lef1_ctnnb1", "mitf_promoter_lef1_ctnnb1_mitf",
))
parts: tuple[Component, ...] = (
    LefRecruitment(lef=lef, beta=client, site=locus.available, occupied=occupied),
    Access(pool=lef).named("lef1_access"),
    Access(pool=occupied).named("lef1_mitf_site_access"),
    m.PmelBinding(factor=m.free, vacant=occupied, bound=reinforced).named("mitf_reinforcement"),
    *(pax.PaxOutput(site=site, active=m.ac.productive, opened=m.ac.opened, closed=m.ac.closed,
                    actb=m.tx.actb_available, aldh2=m.tx.aldh2_available, rna=locus.rna).named(label)
      for site, label in ((occupied, "lef1_output"), (reinforced, "lef1_reinforced_output"))),
    m.PmelOutput(bound=reinforced, opened=m.ac.opened, closed=m.ac.closed, productive=m.ac.productive,
                 actb=m.tx.actb_available, aldh2=m.tx.aldh2_available, rna=locus.rna).named("mitf_autoregulation"),
    synthesis(lef, 0 * U / T, source="Optional nuclear LEF1 supply."),
    degradation(lef, 0.1 / T, source="Borrow free PAX3 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (lef, occupied, reinforced)}
