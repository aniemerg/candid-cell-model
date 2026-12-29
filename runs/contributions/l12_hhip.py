"""PMID 19561611, human HHIP ectodomain and DHH structural work.
doi:10.1038/17611 reports comparable Hip and Ptc-1 affinities for
mammalian Hedgehog ligands. Use the externally accessible pool
delivered by HHAT and COPII, excluding the intact DHH precursor.
Supply extracellular recognition sites at an apposed cell boundary.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_hhat import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LigandPartition(Component):
    source = (
        "Assume competing recognition of one accessible DHH per "
        "HHIP or PTCH1 unit, with permissive metals and negligible "
        "diffusion delay. Use equal encounter rates at 1/(U T) "
        "and 2 T mean residence. Stop before receptor internalization "
        "or second PTCH1 engagement. No automatic SMO activation."
    )
    ligand: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    shielded: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ligand, capacity=limit * ligand, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    trap = cycle(rate=capture * inhibitor * ligand,
                 per_cycle=[move(1, ligand, shielded), spend(1, inhibitor)])
    release = cycle(rate=off * shielded,
                    per_cycle=[move(1, shielded, ligand), form(1, inhibitor)])
    bind = cycle(rate=capture * receptor * ligand,
                 per_cycle=[move(1, ligand, engaged), spend(1, receptor)], publish_extent=True)
    leave = cycle(rate=off * engaged, per_cycle=[move(1, engaged, ligand), form(1, receptor)])


hhip, receptor, shielded, engaged = (
    cell.stock(cytosol, name, U) for name in (
        "external_hhip", "apposed_ptch1", "hhip_dual_dhh", "apposed_ptch1_dual_dhh",
    )
)
parts: tuple[Component, ...] = (
    LigandPartition(ligand=surface, inhibitor=hhip, receptor=receptor,
                    shielded=shielded, engaged=engaged),
    # l02_hhip_shh traps SHH on the same inhibitor pool, a second claim.
    Access(pool=hhip).named("external_hhip_access"),
)
# Compare PTCH1 availability across HHIP pulses at fixed precursor.
# Both complexes retain a DHH N-fragment, a cholesterol and a palmitoyl group.
start: dict[Stock, Quantity] = {s: 0 * U for s in (hhip, receptor, shielded, engaged)}
