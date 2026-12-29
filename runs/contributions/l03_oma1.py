"""Q96E52 PMID 20038677 and PMC4210089. Use a finite cohort of
already active inner-membrane OMA1 facing the IMS. Track S1 cleavage
of long OPA1, retaining the nucleotide on its short GTPase domain.
Index IMS with cytosol as in l11_rcc1l. Restrict its exchange reaction
to the long form. No inference about short-form activity or fusion.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l11_rcc1l import resting, loaded
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class OpaCleavage(Component):
    source = (
        "Assume both nucleotide states equally accessible. One "
        "cleavage per T at unit stocks to compete with RCC1L "
        "exchange. Buffer water and retain bound catalytic zinc."
    )
    enzyme: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(rate=activity * enzyme * long,
                   per_cycle=[move(1, long, short), form(1, remnant)], publish_extent=True)


active, gdp_short, gtp_short, remnant = (
    cell.stock(cytosol, name, U) for name in (
        "ims_active_oma1", "ims_s1_opa1_gdp", "ims_s1_opa1_gtp", "opa1_s1_membrane_remnant",
    )
)
parts: tuple[Component, ...] = (
    degradation(active, 0.5 / T, source="Assume transient activity spanning two exchange times."),
    # This loss and the self-cleavage of l03_oma1_self both draw on the
    # activated pool.
    Access(pool=active).named("ims_active_oma1_access"),
    *(part for long, short, label in ((resting, gdp_short, "gdp"), (loaded, gtp_short, "gtp"))
      for part in (
          OpaCleavage(enzyme=active, long=long, short=short, remnant=remnant).named("oma1_" + label),
          Access(pool=long).named("opa1_access_" + label),
      )),
)
# At fixed accessible RCC1L compare GDP displacement cycles with and
# without active OMA1. Both long states plus both short states count
# OPA1 and total short equals remnant over this brief pulse.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, gdp_short, gtp_short, remnant)}
