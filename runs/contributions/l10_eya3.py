"""A closed H2AX site cohort distinct from the canonical H2AK119 pool.

Q99504 GO:0004725 and GO:0005634. Mammalian H2AX studies
doi:10.1038/nature07849 and doi:10.1038/nature07668 support EYA-mediated
Tyr142 dephosphorylation and the reverse kinase role of WSTF (BAZ1B).
Assume accessible substrates and a free BAZ1B fraction competent to
bind and rewrite. While bound, BAZ1B cannot assemble into l07_bwich.
Use its existing allocation and rapid nucleocytosolic metabolite exchange.
No DNA damage or cell fate model.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs import expression_sources
from runs.contributions.l07_bwich import baz1b
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from cellmodel import proportional, share
from runs.nuclear_inventory import nucleus
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HistoneTyrosineCycle(Component):
    source = (
        "Assume one T for hydrolysis and capture at unit inputs, 2 T "
        "unproductive residence and 1 T writing at unit ATP. Water buffered."
    )
    phosphatase: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    erase_rate = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    writing = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    allocation = share(bound, capacity=ceiling * bound, grant=proportional)
    erase = cycle(rate=erase_rate * phosphatase * marked,
                  per_cycle=[spend(1, marked), form(1, vacant), form(1, pi)], publish_extent=True)
    dock = cycle(rate=binding * writer * vacant,
                 per_cycle=[spend(1, writer), spend(1, vacant), form(1, bound)])
    undock = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, writer), form(1, vacant)])
    rewrite = cycle(
        rate=writing * bound * donor,
        per_cycle=[spend(1, bound), spend(1, donor), form(1, writer), form(1, marked), form(1, spent)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_eya3", U)
marked = cell.stock(nucleus, "h2ax_y142p", U)
vacant = cell.stock(nucleus, "h2ax_y142_free", U)
bound = cell.stock(nucleus, "h2ax_baz1b", U)
reaction = HistoneTyrosineCycle(phosphatase=active, writer=baz1b, marked=marked, vacant=vacant,
                                 bound=bound, donor=atp_c, spent=adp_c, pi=phosphate_c)
# Supply a marked pulse with B-WICH partners. Count all three H2AX states.
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, marked: 0 * U, vacant: 0 * U, bound: 0 * U}


# EYA3 (UniProt Q99504, RHEA:10684) supplies the nucleus pool read by HistoneTyrosineCycle.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "EYA3", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
