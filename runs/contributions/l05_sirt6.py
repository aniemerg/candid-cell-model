"""R-HSA-9604834. Podocyte work PMID 28871079 motivates an
optional H3K9ac-responsive fraction at both promoters. Interpret
the l05_notch1 acetylated footprint as H3K9ac in this comparison.
Start NOTCH4 with a conditional acetylated footprint. Occupancy
excludes transcription until escape, and productive deacetylation
leaves an unmarked site. No NOTCH4 reacetylation in this window.
Compare the NOTCH1 precursor with equal enzyme and NAD and different
NOTCH4 site pulses. Count one promoter and one SIRT6 in each complex.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l05_notch1 as n, l07_sirt1 as s, transcription as tx
from runs.contributions.l07_cdh1 import OccupiedCadherin
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PromoterReset(Component):
    source = (
        "Assume 1/T unit-input binding and 2 T residence as for CBP. "
        "Borrow SIRT1 0.5/T at unit NAD, water buffered. Return "
        "acetyl-ADP-ribose for OARD1 and one nicotinamide."
    )
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nam: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * enzyme * marked,
                 per_cycle=[spend(1, enzyme), spend(1, marked), form(1, bound)])
    leave = cycle(rate=escape * bound,
                  per_cycle=[spend(1, bound), form(1, enzyme), form(1, marked)])
    reset = cycle(rate=activity * bound * nad,
                  per_cycle=[spend(1, bound), spend(1, nad), form(1, enzyme),
                             form(1, vacant), form(1, nam), form(1, acetyl)], publish_extent=True)


active, first, fourth, marked, vacant, precursor = (
    cell.stock(nucleus, name, U) for name in (
        "active_sirt6", "sirt6_notch1", "sirt6_notch4", "notch4_h3k9ac", "notch4_vacant", "notch4_precursor",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=active).named("sirt6_access"),
    synthesis(active, 0 * U / T, source="Conditional promoter-competent pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime for free enzyme."),
    *(part for label, site, occupied, bare in (
        ("notch1", n.marked, first, n.vacant), ("notch4", marked, fourth, vacant),
    ) for part in (
        Access(pool=occupied).named(label + "_sirt6_access"),
        PromoterReset(enzyme=active, marked=site, bound=occupied, vacant=bare,
                      nad=s.nad, nam=s.nicotinamide, acetyl=s.acetyl_adpr).named(label + "_sirt6"),
    )),
    OccupiedCadherin(bound=marked, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                     actb=tx.actb_available, aldh2=tx.aldh2_available, rna=precursor).named("notch4_output"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, first, fourth, marked, vacant, precursor)}
