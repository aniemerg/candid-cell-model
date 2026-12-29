"""Follow a pulse of one BTB client and a mismatched partner.

Q9UF56 GO:0006515 and GO:0031146. Structural and biochemical evidence
(doi:10.1038/s41586-020-2636-7) supports discrimination of heterodimers
from stable homodimers. Model perfect sparing of native pairs as a
limiting case. Assume one subunit tagged per mismatch, with its partner
released. No generic monomer disposal. Assume equal collision rates,
with a symmetry factor for identical partners. At unit amounts, allow
tagging to compete with repair over 1 T. Count two clients per native
dimer, one each in mismatches, tagged, occupied and peptide pools."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions import l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor


class BTBSelection(Component):
    source = __doc__
    client: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    native: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    separation = parameter(1 / T, nonnegative=True)
    tagging = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(
        rate=pairing * client * client * 0.5,
        per_cycle=[spend(2, client), form(1, native)],
    )
    mispair = cycle(
        rate=pairing * client * partner,
        per_cycle=[spend(1, client), spend(1, partner), form(1, mixed)],
    )
    dissociate = cycle(
        rate=separation * mixed,
        per_cycle=[spend(1, mixed), form(1, client), form(1, partner)],
    )
    commit = cycle(
        rate=tagging * ligase * mixed * donor,
        per_cycle=[spend(1, mixed), spend(1, donor), form(1, partner), form(1, tagged)],
        publish_extent=True,
    )


client = cell.stock(cytosol, "btb_client", U)
partner = cell.stock(cytosol, "btb_mismatch_partner", U)
native = cell.stock(cytosol, "btb_native_dimer", U)
mixed = cell.stock(cytosol, "btb_mixed_dimer", U)
ligase = cell.stock(cytosol, "active_scf_fbxl17", U)
tagged = cell.stock(cytosol, "tagged_btb", U)
occupied = cell.stock(cytosol, "proteasome_btb", U)
peptides = cell.stock(cytosol, "btb_peptide_equivalents", U)
reaction = BTBSelection(
    client=client,
    partner=partner,
    native=native,
    mixed=mixed,
    ligase=ligase,
    tagged=tagged,
    donor=donor,
)
parts: tuple[Component, ...] = (reaction, 
    p.Access(pool=client).named("btb_pair_access"),
    p.Access(pool=mixed).named("btb_mixed_access"),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_btb"),
    p.Process(bound=occupied, free=p.free, products=peptides).named("process_btb"),
    *(
    process for enzyme in (ligase,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    client: 0 * U,
    partner: 1 * U,
    native: 0 * U,
    mixed: 0 * U,
    ligase: 1 * U,
    tagged: 0 * U,
    occupied: 0 * U,
    peptides: 0 * U,
}
