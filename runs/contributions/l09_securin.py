"""A post-envelope-breakdown securin pulse in the mitotic cytosol.

R03 CPX-6087 Description, inferred assembly with unresolved multiplicities.
PMC2173548 connects human securin degradation to checkpoint satisfaction.
Use opposed KMN pairs as a graded proxy, without claiming all chromosomes
are attached. PMC4193920 Fig. 1A reports 4–5 times more free securin than
separase-associated securin in prometaphase-arrested HeLa cells. Borrow
4:1 for a normalized pulse and slower tagging of the associated fraction.
No separase output is inferred after the two tagged cohorts merge.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.contributions.l01_stag2 import paired
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MitoticTagging(Component):
    source = (
        "CPX-6087 GO:0031145. At 0.5 U paired domains, 1 U active APC/C "
        "and 1 U precharged donor packages, assume mean 1 T for free "
        "securin and twice as long for associated securin. These are "
        "effective times, not measured mitotic kinetics."
    )
    ligase: Stock = reads_amount(U)
    opposed: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    associated: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    activity = parameter(2 / (U * U * U * T), nonnegative=True)
    protection = parameter(0.5, within=(0, 1))
    tag_free = cycle(
        rate=activity * opposed * ligase * donor * free,
        per_cycle=[spend(1, free), spend(1, donor), form(1, tagged)],
        publish_extent=True,
    )
    tag_associated = cycle(
        rate=protection * activity * opposed * ligase * donor * associated,
        per_cycle=[spend(1, associated), spend(1, donor), form(1, tagged)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "competent_apc_cdc20", U)
free = cell.stock(cytosol, "free_securin", U)
associated = cell.stock(cytosol, "separase_associated_securin", U)
tagged = cell.stock(cytosol, "tagged_securin", U)
occupied = cell.stock(cytosol, "proteasome_securin", U)
products = cell.stock(cytosol, "securin_peptide_equivalents", U)
supply = synthesis(active, 0.1 * U / T, source="Assume 1 U assembled, checkpoint-sensitive APC/C.")
loss = degradation(active, 0.1 / T, source="Assume 10 T lifetime before optional FZR1 exchange.")
tagging = MitoticTagging(ligase=active, opposed=paired, donor=donor,
                         free=free, associated=associated, tagged=tagged)
delivery = Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_securin")
processing = p.Process(bound=occupied, free=p.free, products=products).named("process_securin")
parts: tuple[Component, ...] = (supply, loss, tagging, delivery, processing)
# No opposed pairs initially. Tagging waits for the shared attachment model.
start: dict[Stock, Quantity] = {
    active: 1 * U, free: 0.8 * U, associated: 0.2 * U, tagged: 0 * U,
    occupied: 0 * U, products: 0 * U,
}
