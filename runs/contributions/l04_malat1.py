"""PMID 25719671, PMC4779075. An m6A switch exposes a MALAT1
binding site indirectly. Borrow the eightfold affinity ratio from
isolated hairpin measurements, assigning it to accessibility on
association with equal residence. Assume one 3:1 C1:C2 tetramer per
available site in the full nuclear transcript, using the exchangeable
cohort of l04_hnrnpc. No claim of direct methyl recognition.
Compare WMM amounts at fixed MALAT1 for HNRNPC available to CBC-Am
and PHAX. One SAM becomes SAH per marked RNA. Count free and occupied
forms in each RNA state and three C1 plus one C2 per occupied unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_hnrnpc as reader, l04_wmm as writer
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class MalatContact(Component):
    source = (
        "Borrow 1 T unit capture for exposed RNA and assume 1 T residence. "
        "Use cooperative dilute capture as in CapClassification."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    exposed = parameter(1, within=(0, 1))
    capture = parameter(1 / (U * U * U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * exposed * first * first * first * second * rna,
                 per_cycle=[move(1, rna, held), spend(3, first), spend(1, second)])
    detach = cycle(rate=release * held,
                   per_cycle=[move(1, held, rna), form(3, first), form(1, second)])


plain, marked, weak, strong = states = tuple(
    cell.stock(nucleus, "malat1_" + key, U) for key in ("plain", "m6a", "hnrnpc", "m6a_hnrnpc")
)
parts: tuple[Component, ...] = (
    Access(pool=reader.second).named("hnrnpc2_access"),
    # Borrow WMM 1 T unit-input methylation, restricted to unbound RNA.
    writer.NuclearMark(enzyme=writer.wmm, donor=writer.sam, product=writer.sah,
                       joined=plain, tagged=marked).named("malat1_methylation"),
    *(MalatContact(first=reader.pore.c1, second=reader.second, rna=rna,
                   held=held, exposed=fraction).named(name)
      for name, rna, held, fraction in (
          ("plain_malat1_contact", plain, weak, 0.125), ("m6a_malat1_contact", marked, strong, 1),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
