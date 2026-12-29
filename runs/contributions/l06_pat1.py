"""Track a luminal proline pulse through PAT1 and cytosolic EPRS1.

Compare equal proline with different initial acid partitions. Sum luminal,
free and charged proline. The shared acid + displaced stock includes zinc
antiport and ATP-driven recovery. No pH or membrane potential inferred.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions import l08_zinc as zn
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProlineExport(Component):
    source = (
        "Q7Z2H8 rows 506252-3 (IDA) and 506275 (HDA). Assume 1:1 lumen "
        "to cytosol symport with negligible reverse flux during this pulse. "
        "PMID 16531028, human Caco-2 uptake, proton gradient increased "
        "apparent proline affinity rather than maximal velocity. Borrow that "
        "shape only. At reference 2 U acid half saturation is 0.5 U proline. "
        "Kinetic scales and shared acid allocation are synthetic."
    )
    carrier: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    budget = share(acid, capacity=ceiling * acid, grant=proportional)
    turnover = parameter(1 / T, nonnegative=True)
    export = cycle(
        rate=turnover * carrier * (acid * lumen / (acid * lumen + 1 * U * U)),
        per_cycle=[move(1, lumen, free), move(1, acid, displaced)], publish_extent=True,
    )


class ProlineCharging(Component):
    source = (
        "Human EPRS1 UniProt P07814, EC 6.1.1.15. Count prolyl sites only, "
        "other domain implicit. Borrow WARS1 pulse scaling in U and T for "
        "a low-substrate approximation. Stop at aminoacylated tRNA."
    )
    ligase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    charge = cycle(
        rate=activity * ligase * free * empty * atp,
        per_cycle=[spend(1, free), spend(1, atp), move(1, empty, charged),
                   form(1, released), form(1, phosphate)], publish_extent=True,
    )


carrier = cell.stock(zn.lysosome, "active_pat1", U)
lumen = cell.stock(zn.lysosome, "proline", U)
free = cell.stock(cytosol, "proline", U)
ligase = cell.stock(cytosol, "active_eprs1", U)
empty = cell.stock(cytosol, "free_trna_pro", U)
charged = cell.stock(cytosol, "charged_trna_pro", U)
transport = ProlineExport(carrier=carrier, lumen=lumen, free=free, acid=zn.acid, displaced=zn.displaced)
charging = ProlineCharging(ligase=ligase, free=free, empty=empty, charged=charged,
                           atp=atp_c, released=amp, phosphate=ppi)
parts: tuple[Component, ...] = (transport, charging, *(
    part for protein in (carrier, ligase) for part in (
        synthesis(protein, 0.025 * U / T, source="Illustrative supply including localization."),
        degradation(protein, 0.05 / T, source="Slow replacement at initial balance."),
    )
))
# Supply lumen proline explicitly for the comparison. No background inferred.
start: dict[Stock, Quantity] = {
    carrier: 0.5 * U, ligase: 0.5 * U, lumen: 0 * U, free: 0 * U, empty: 1 * U, charged: 0 * U,
}
