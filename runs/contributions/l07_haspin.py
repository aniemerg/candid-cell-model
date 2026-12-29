"""Mitotic H3T3 phosphorylation can retain the shared passenger complex.

Q8TF76. Use threonine rather than the generic serine annotation for
this substrate (human Haspin, PMID 19918057). PMID 20705812 supports
Survivin recognition of H3T3ph and centromeric passenger accumulation.
Follow the l10_passenger_sumo convention of one intact CPC per
chromosomal Aurora B after nuclear envelope breakdown.

Supply 0.25 U centromere-eligible T3 positions within the same four
H3 equivalents. Compare 0 and 0.5 U active Haspin. Assume localized
CPC first releases this tail before SUMO editing or KLHL13 relocation.
Track spindle-bound cargo alongside retained and released CPC. Free
T3 plus phospho-T3 plus retained equals supplied sites. Each marked
site spent one ATP. Ignore dephosphorylation in this early pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l09_klhl13 import chromosomal
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HaspinTransfer(Component):
    source = (
        "PMID 19918057 reports rapid equilibrium random substrate binding "
        "on peptides. Approximate independent occupancy with synthetic "
        "1 U ATP and 0.25 U tail half-scales and 1/T turnover. Buffer Mg."
    )
    active: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    phosphorylate = cycle(
        rate=activity * active * tail / (tail + 0.25 * U) * atp / (atp + 1 * U),
        per_cycle=[move(1, tail, marked), move(1, atp, adp)], publish_extent=True,
    )


class PassengerRetention(NucleosomeContact):
    source = "PMID 20705812. One accessible Survivin per CPC, illustrative 2 T reader residence."


active = cell.stock(cytosol, "mitotic_haspin", U)
tail = cell.stock(cytosol, "centromeric_h3t3", U)
marked = cell.stock(cytosol, "centromeric_h3t3ph", U)
retained = cell.stock(cytosol, "centromeric_h3t3ph_passenger", U)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (active, tail, marked, retained)}
writer = HaspinTransfer(active=active, tail=tail, marked=marked, atp=atp_c, adp=adp_c)
reader = PassengerRetention(reader=chromosomal, free=marked, bound=retained)
parts: tuple[Component, ...] = (
    writer, reader,
    pt.synthesis(active, 0 * U / T, source="Optional activated mitotic kinase pulse."),
    pt.degradation(active, 0.1 / T, source="Borrow 10 T effective lifetime from mitotic SENP3."),
)
