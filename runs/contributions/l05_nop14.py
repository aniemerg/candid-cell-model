"""P78316 PMID 27798105 and human processome PMID 34516797.
Supply the NOP14 and NOC4L component of the existing UTP14A
recruitment step separately. Assume one functional unit each.
The combined inventory represents matching recruitment partners,
without asserting a stable binary intermediate in isolation.

Replace the 1 U preallocated recruitment sets in l05_emg1 with
free inputs. At fixed NOC4L compare occupied UTP14A, EMG1 arrival
and 18S methylation across NOP14 supplies. Count both chains in
free and occupied sets through each EMG1 release. Existing EMG1
turnover, basal arrival and nuclear import remain separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l05_emg1 import partners
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Nop14Supply(Component):
    source = "Assume stable allocation over one recruitment pulse and 1 T assembly at 1 U partner."
    nop14: Stock = reads_amount(U)
    noc4l: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    supply = cycle(rate=association * nop14 * noc4l,
                   per_cycle=[spend(1, nop14), spend(1, noc4l), form(1, available)], publish_extent=True)


nop14 = cell.stock(nucleus, "available_nop14", U)
noc4l = cell.stock(nucleus, "available_noc4l", U)
parts: tuple[Component, ...] = (
    Nop14Supply(nop14=nop14, noc4l=noc4l, available=partners),
    *(rule for s, name in ((nop14, "nop14"), (noc4l, "noc4l")) for rule in (
        Access(pool=s).named(name + "_access"),
        synthesis(s, 0 * U / T, source="Conditional nucleolar delivery."),
        degradation(s, 0.1 / T, source="Borrow 10 T unbound UTP14A lifetime."),
    )),
)
start: dict[Stock, Quantity] = {nop14: 0 * U, noc4l: 0 * U}


# NOP14 (UniProt P78316, GO:0005730) supplies the nucleus pool read by Nop14Supply.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "NOP14", nop14, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
