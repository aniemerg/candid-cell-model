"""O75027 RHEA:67028. Optional glutathione-coordinated cluster cohort.

PMID 33157103 ABCB7 ATPase apparent Mg-ATP Km 0.54 mM with
[2Fe-2S](GS)4 versus 5.3 mM without. Use only the loaded scale,
assuming 1 mM/U matrix ATP and permissive Mg. Borrow one ATP per
cargo from the curated equation. Actual coupling and physiological
export species remain uncertain. Omit uncoupled ATPase.

Resolve arrival into the cytosolic donor pathway as an effective relay
including outer membrane transit and ligand exchange, with unknown
intermediates. No direct transporter to GLRX3 handoff assumed. Count
four GSH equivalents per input cluster, retained in the ligand ledger
on transfer without inferring availability for free GSH reactions.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_bola2 import discharged, donor
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ClusterExport(Component):
    source = (
        "Assume 1 U apparent cargo midpoint and 1/T saturated transport. "
        "CPX-6861 requires two clusters. Pool both loading steps into "
        "one dilute completion at the reciprocal anamorsin transfer "
        "timescale with 1 U cluster. Count carrier dimers."
    )
    carrier: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    ligands: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    relay = parameter(1 / (U * U * T), nonnegative=True)
    export = cycle(
        rate=turnover * carrier * inside / (1 * U + inside) * atp / (0.54 * U + atp),
        per_cycle=[spend(1, inside), spend(1, atp), form(1, outside), form(1, adp), form(1, pi)],
        publish_extent=True,
    )
    load = cycle(
        rate=relay * empty * outside * outside,
        per_cycle=[spend(1, empty), spend(2, outside), form(1, full), form(8, ligands)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_abcb7_dimer", U)
inside = cell.stock(matrix, "gs4_bound_2fe2s", U)
outside = cell.stock(cytosol, "gs4_bound_2fe2s", U)
ligands = cell.stock(cytosol, "processed_cluster_ligand_equivalents", U)
route = ClusterExport(carrier=active, inside=inside, outside=outside, atp=atp_m,
                      adp=adp_m, pi=phosphate, empty=discharged, full=donor, ligands=ligands)
# ABCB7 forms a 2-chain enzyme. Mature ABCB7 counts particles.
# Scale the nominal particle supply by its number of chains.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
abcb7_assembly = homomer(
    "ABCB7", matrix, active, ((1, 1, 2),),
    particles=True, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB O75027 (ABCB7), RHEA:67028, PMID 30765471. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(abcb7_assembly.chain, 2 * (0.05 * U / T), source="Assume unit inner membrane dimer delivery balance."),
    degradation(active, 0.05 / T, source="Borrow 20 T phosphate carrier lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, inside: 0 * U, outside: 0 * U, ligands: 0 * U}
parts = (*parts, *abcb7_assembly.parts)
start.update(abcb7_assembly.start)
