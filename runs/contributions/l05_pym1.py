"""Release an EJC reader independently of translation.

Q9BRP8 PMID 19410547 supports PYM binding MAGOH-Y14. PMID 40161626
finds PYM1-dependent translation-independent destabilization in HEK293.
Assume transfer to MAGOHB-Y14 as in CPX-680 and a small susceptible
fraction of both proxy cohorts. ACTB and ALDH2 site classes are unknown.
The basal residual route retains its background disassembly assumption.

Compare positive reader engagement with low translation at equal
message input across extra cytosolic PYM1 pulses. Follow POLDIP3
recruitment and reader reuse. Include both PYM-bound dimers in reader
and PYM1 balances. Reader return includes implicit nuclear recycling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l04_ejc as ejc
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PymDisassembly(Component):
    source = (
        "Assume effective 0.1/T capture at unit PYM1, one fifth of "
        "background disassembly, and 1 T release time for a retained pair."
    )
    active: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    capture = parameter(0.1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    strip = cycle(rate=capture * active * bound,
                  per_cycle=[move(1, bound, held), spend(1, active)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, available), form(1, active)])


active = cell.stock(cytosol, "free_pym1", U)
actb = cell.stock(cytosol, "pym1_magohb_y14_from_actb", U)
aldh2 = cell.stock(cytosol, "pym1_magohb_y14_from_aldh2", U)
parts: tuple[Component, ...] = (
    *(rule for bound, held, label in ((ejc.actb_bound, actb, "actb"), (ejc.aldh2_bound, aldh2, "aldh2"))
      for rule in (
          PymDisassembly(active=active, bound=bound, held=held, available=ejc.free).named("pym1_" + label),
          Access(pool=bound).named("ejc_bound_" + label),
      )),
    Access(pool=active).named("pym1_access"),
    synthesis(active, 0 * U / T, source="Optional cytoplasmic PYM1 pulse."),
    degradation(active, 0.05 / T, source="Borrow free eEF2 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, actb, aldh2)}


# PYM1 (UniProt Q9BRP8, GO:0043022) supplies the cytosol pool read by PymDisassembly.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "PYM1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
