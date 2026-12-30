"""Q53H54 GO:0102522 and GO:0031591. IUBMB EC 2.5.1.114 and
EC 2.1.1.282 distinguish aminocarboxypropyl transfer (MTA product)
from subsequent methylation (SAH product). Model the ordered eukaryotic
pathway up to the TYW3 product. It remains a precursor for completion,
not a count of mature or charged tRNA available for decoding.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l04_dtwd2 import mta
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WyosineTransfer(Component):
    source = (
        "One position 37 per cytosolic tRNA-Phe. Assume rapid SAM and "
        "product exchange with nucleus as in l04_elp3. At 4 U donor and "
        "unit catalyst allow one transfer per T, matching U6 modification."
    )
    active: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * active * donor * acceptor,
                     per_cycle=[move(1, acceptor, modified), move(1, donor, spent)],
                     publish_extent=True)


tyw2 = cell.stock(cytosol, "active_tyw2", U)
tyw3 = cell.stock(cytosol, "active_tyw3", U)
early = cell.stock(cytosol, "trna_phe_demethylwyosine", U)
middle = cell.stock(cytosol, "trna_phe_after_tyw2", U)
late = cell.stock(cytosol, "trna_phe_after_tyw3", U)
add_sidechain = WyosineTransfer(active=tyw2, acceptor=early, modified=middle,
                               donor=sam, spent=mta).named("tyw2_transfer")
methylate = WyosineTransfer(active=tyw3, acceptor=middle, modified=late,
                            donor=sam, spent=sah).named("tyw3_transfer")
parts: tuple[Component, ...] = (add_sidechain, methylate, *(
    p for e in (tyw2, tyw3) for p in (
        synthesis(e, 0.1 * U / T, source="Assume steady assembly at one U."),
        degradation(e, 0.1 / T, source="Borrow THUMPD2 lifetime of 10 T."),
    )
))
# Optional precursor pulse. Sum the three tRNA forms to recover its input.
start: dict[Stock, Quantity] = {tyw2: 1 * U, tyw3: 1 * U, early: 0 * U, middle: 0 * U, late: 0 * U}


# TYW2 (UniProt Q53H54, RHEA:36355) supplies the cytosol pool read by WyosineTransfer.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "TYW2", tyw2, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# TYW3 (UniProt Q6IPR3, RHEA:36635) supplies the cytosol pool read by WyosineTransfer.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth_tyw3 = expression_sources.replace_supply(
    parts, "TYW3", tyw3, route="rapid", existing_message=True,
)
parts = expression_birth_tyw3.parts
start.update(expression_birth_tyw3.start)
