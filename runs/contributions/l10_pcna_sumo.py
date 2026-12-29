"""Nuclear PCNA recycling pulse and SUMO1-dependent PARI occupancy.

Reactome R-HSA-4615910 assigns transfer to SUMO1:C93-UBE2I. Interpret
the l09_arf charged pool as SUMO1-loaded UBC9 here. A single transfer
marks one subunit per released ring at K164, one of multiple human
sites reported by Gali et al. (PMID 22457066). Fold RFC facilitation
into apparent transfer at fixed permissive RFC. Treat recycled clamps
as available for this step, without inferring modification during unloading.

PMC3267324 Fig 1F shows preferential PARI binding to a PCNA-SUMO1
fusion in pulldowns. Apply only that ordering to native clamps.
Bound rings retain their tag status and one PARI. Free plus bound rings
extend the ATAD5 balance. Stop at recruitment over a short pulse,
omitting tag removal and new clamp loading.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l01_atad5 import free
from runs.contributions.l09_arf import charged, free as ubc9
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ClampMark(Component):
    source = (
        "Assume slow marking (10 T at 1 U charged donor) for rare SUMO-PCNA. "
        "Assume 1 T residence on plain rings and twofold longer on tagged "
        "rings at equal encounter rate. No measured affinity ratio. "
        "Allow 2 pools/T for competing access as in ATAD5."
    )
    ring: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    plain_complex: Stock = reads_amount(U)
    sumo_complex: Stock = reads_amount(U)
    transfer = parameter(0.1 / (U * T), nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    marked_off = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    rings = share(ring, capacity=limit * ring, grant=proportional)
    readers = share(reader, capacity=limit * reader, grant=proportional)
    tag = cycle(
        rate=transfer * ring * donor,
        per_cycle=[move(1, ring, marked), move(1, donor, empty)],
        publish_extent=True,
    )
    bind = cycle(
        rate=encounter * reader * ring,
        per_cycle=[spend(1, reader), move(1, ring, plain_complex)],
    )
    release = cycle(
        rate=off * plain_complex,
        per_cycle=[form(1, reader), move(1, plain_complex, ring)],
    )
    bind_marked = cycle(
        rate=encounter * reader * marked,
        per_cycle=[spend(1, reader), move(1, marked, sumo_complex)],
    )
    release_marked = cycle(
        rate=marked_off * sumo_complex,
        per_cycle=[form(1, reader), move(1, sumo_complex, marked)],
    )


marked = cell.stock(nucleus, "sumo1_pcna_ring", U)
pari = cell.stock(nucleus, "free_parpbp_pari", U)
plain = cell.stock(nucleus, "pari_pcna", U)
bound = cell.stock(nucleus, "pari_sumo1_pcna", U)
reaction = ClampMark(
    ring=free, donor=charged, empty=ubc9, marked=marked, reader=pari,
    plain_complex=plain, sumo_complex=bound,
)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(pari, 0.01 * U / T, source="Assume one reader per five pulse rings."),
    degradation(pari, 0.05 / T, source="Borrow free ATAD5 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {pari: 0.2 * U, marked: 0 * U, plain: 0 * U, bound: 0 * U}
