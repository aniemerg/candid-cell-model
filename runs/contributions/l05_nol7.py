"""Q9UMY1. Human SSU structures PMID 34516797 and human cell
pre-rRNA processing PMID 37246770 support NOL7 involvement early
in 18S biogenesis. Assume one NOL7 completes a UTP-A-associated
set before spacer docking. Reallocate any conditional incomplete
sets from l05_processome.available. The RNA-engaged product joins
l04_utpa.captured and recycles as a complete set after remodeling.
No extra Pol I transcription or separate cleavage by NOL7 assumed.
At 0.25 U free NOL7 take 1 T for recruitment. Borrow UTP-A capture
at 2/(U T), assume 0.5/T escape and free loss over 10 T without
converting hepatocyte protein half-lives."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from cellmodel import proportional, share
from runs.contributions.l04_utpa import captured
from runs.contributions.l07_sl1 import pre_rrna


class Nol7Recruitment(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    incomplete: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    partition = share(ready, capacity=ceiling * ready, grant=proportional)
    binding = parameter(4 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    docking = parameter(2 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * active * incomplete,
                    per_cycle=[spend(1, active), spend(1, incomplete), form(1, ready)])
    escape = cycle(rate=release * ready,
                   per_cycle=[spend(1, ready), form(1, active), form(1, incomplete)])
    capture = cycle(rate=docking * ready * precursor,
                    per_cycle=[spend(1, ready), spend(1, precursor), form(1, captured)],
                    publish_extent=True)


active = cell.stock(nucleus, "free_nol7", U)
incomplete = cell.stock(nucleus, "ssu_without_nol7", U)
ready = cell.stock(nucleus, "nol7_spacer_ready", U)
reaction = Nol7Recruitment(
    active=active,
    incomplete=incomplete,
    ready=ready,
    precursor=pre_rrna,
    captured=captured,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    incomplete: 0 * U,
    ready: 0 * U,
}


# NOL7 (UniProt Q9UMY1, GO:0032040) supplies the nucleus pool read by Nol7Recruitment.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_nol7 = measured_lifetime("NOL7", active)
parts = life_nol7.renew(parts)
start.update(life_nol7.start)
expression_birth = expression_sources.replace_supply(
    parts, "NOL7", life_nol7.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
