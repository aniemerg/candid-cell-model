"""An optional epithelial receptor pulse on the cytosolic membrane face.

P08922 rows 145278, 145282 (P29350), 145296. Mammalian receptor
clustering (doi:10.1038/s41467-026-69630-7) motivates starting with
already competent receptor pairs. PMID 11266449, mouse epithelial and
binding studies, supports preferential SHP-1 engagement of phospho-Ros
and negative regulation. No ligand dose, downstream fate or specific
human residue assignment. Track one docking site per effective pair.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RosSignal(Component):
    source = (
        "Assume transphosphorylation within competent pairs, one ATP per "
        "site and retained catalytic competence in all states. A recruited "
        "SHP-1 can dissociate or dephosphorylate and release. Assume unit "
        "hazards per T at unit inputs and equal exit hazards of 0.5/T. "
        "Allow two free-pool withdrawals per T including retirement. "
        "Mg, water and protons buffered."
    )
    available: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    hydrolysis = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    sites = share(available, capacity=ceiling * available, grant=proportional)
    enzymes = share(phosphatase, capacity=ceiling * phosphatase, grant=proportional)
    modify = cycle(
        rate=activity * available * atp,
        per_cycle=[move(1, available, phosphorylated), move(1, atp, adp)],
        publish_extent=True,
    )
    bind = cycle(
        rate=association * phosphorylated * phosphatase,
        per_cycle=[spend(1, phosphorylated), spend(1, phosphatase), form(1, occupied)],
    )
    leave = cycle(
        rate=departure * occupied,
        per_cycle=[spend(1, occupied), form(1, phosphatase), form(1, phosphorylated)],
    )
    reset = cycle(
        rate=hydrolysis * occupied,
        per_cycle=[spend(1, occupied), form(1, phosphatase), form(1, available), form(1, phosphate)],
        publish_extent=True,
    )


ros1 = cell.stock(cytosol, "surface_competent_ros1_pairs", U)
modified = cell.stock(cytosol, "phospho_ros1_pairs", U)
shp1 = cell.stock(cytosol, "available_shp1", U)
bound = cell.stock(cytosol, "shp1_phospho_ros1", U)
signal = RosSignal(available=ros1, phosphorylated=modified, phosphatase=shp1,
                   occupied=bound, atp=atp_c, adp=adp_c, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    signal,
    *(p for protein in (ros1, shp1) for p in (
        synthesis(protein, 0 * U / T, source="No continuing supply in this defined pulse."),
        degradation(protein, 0.1 / T, source="Assume 10 T mean lifetime in free starting state."),
    )),
)
# Add e.g. 0.25 U receptor pairs and 0.5 U SHP-1. Bound counts in both
# protein balances and with modified in retained phosphate.
start: dict[Stock, Quantity] = {s: 0 * U for s in (ros1, modified, shp1, bound)}
