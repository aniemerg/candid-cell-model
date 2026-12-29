"""R-HSA-427409, mouse inference. Represent a supplied rDNA cohort
with TTF-I already at the promoter-proximal T0 site. Distinguish this
from downstream termination sites. Adopt the wrapped H4ac4 and H3K9me2
context of l04_norc_hdac. Exchange an initial ready slot for each
supplied T0 opportunity. Allow pRNA-bound NoRC to engage T0 and
recruit SIN3A. Assume release of the RNA to the shared guide pool on
handoff. No extra methylation or remodeling after handoff.

Compare equal T0 and active NoRC pulses with and without pRNA for
SIN3A allocation and DNMT3B recruitment. Count guided and docked in
both pRNA and NoRC totals. Each docked site transfers to the existing
held pool with NoRC intact, with TTF-I remaining implicit on the site.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_norc_dnmt as methyl, l04_norc_hdac as hdac
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class T0Handoff(Component):
    source = "Assume 1 T recruitment at unit SIN3A as for the prepositioned route."
    docked: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(rate=capture * docked * enzyme,
                     per_cycle=[move(1, docked, held), spend(1, enzyme), form(1, guide)],
                     publish_extent=True)


site = cell.stock(nucleus, "ttf1_t0_rdna_h4_ac4", U)
guided = cell.stock(nucleus, "prna_norc", U)
docked = cell.stock(nucleus, "prna_norc_ttf1_t0", U)
parts: tuple[Component, ...] = (
    Access(pool=methyl.guide).named("prna_target_access"),
    Access(pool=guided).named("prna_norc_access"),
    Access(pool=docked).named("prna_norc_t0_access"),
    # Match 1 T capture and 2 T residence from NoRC assembly.
    CapPartner(cap=methyl.guide, partner=methyl.norc.active, occupied=guided,
               association=1 / (U * T)).named("norc_load_prna"),
    CapPartner(cap=site, partner=guided, occupied=docked,
               association=1 / (U * T)).named("norc_dock_t0"),
    T0Handoff(docked=docked, enzyme=hdac.sin.complex_free, guide=methyl.guide, held=hdac.held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, guided, docked)}
