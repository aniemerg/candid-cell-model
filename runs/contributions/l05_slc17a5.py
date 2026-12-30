"""Q9NRA2 GO:0015538 and human sialin transport (PMID 21781115).
Assume one proton per liberated Neu5Ac and outward flux under acidic
luminal conditions. Borrow SLC45A1's 1/T timing at 2 U acid, and allow
all consumers together one acid pool per T. Supply free lysosomal
Neu5Ac only for a breakdown pulse. CMAS uses the EC 2.7.7.43 balance
(mouse UniProt Q99KK2), with fast nucleocytosolic solute exchange and
assumed 1 U/T transfer at unit partners. It also sees NANS-derived sugar."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.bridge_supply import assemble_supply
from runs.contributions.l08_zinc import lysosome
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.nuclear_inventory import nucleus
from runs.contributions.l08_zinc import acid, displaced
from runs.contributions.l01_nans import neu5ac
from runs.contributions.l12_sgpl1 import ctp
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_st6galnac2 import cytosolic_donor


class SialicSalvage(Component):
    source = __doc__
    carrier: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cmas: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ctp: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    transport = parameter(0.5 / (U * U * T), nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    # l11_znt4.ZincAccess allocates the shared lysosomal proton stock.
    export = cycle(
        rate=transport * carrier * lumen * acid,
        per_cycle=[move(1, lumen, free), move(1, acid, displaced)],
        publish_extent=True,
    )
    activate = cycle(
        rate=activation * cmas * free * ctp,
        per_cycle=[spend(1, free), spend(1, ctp), form(1, donor), form(1, ppi)],
        publish_extent=True,
    )


carrier = cell.stock(lysosome, "active_sialin", U)
lumen = cell.stock(lysosome, "neu5ac", U)
cmas = cell.stock(nucleus, "active_cmas", U)
reaction = SialicSalvage(
    carrier=carrier,
    lumen=lumen,
    cmas=cmas,
    acid=acid,
    displaced=displaced,
    free=neu5ac,
    ctp=ctp,
    donor=cytosolic_donor,
    ppi=ppi,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (carrier, cmas,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    carrier: 1 * U,
    lumen: 0 * U,
    cmas: 1 * U,
}


# Human CMAS, UniProtKB 2026_04 Q8NFW8. Combine folding and nuclear delivery into one
# effective transit.
# UniProtKB Q8NFW8, RHEA:80843, inferred by similarity.
# The reported organization contains 2 groups of 2 chains.
# Count 4 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
cmas_assembly, expression_birth = assemble_supply(
    parts, "CMAS", cmas, nucleus, ((1, 1, 2), (2, 2, 4)),
    route="nuclear", existing_message=True, shared=False,
    association=1 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="CMAS precursor loss is illustrative. UniProtKB Q8NFW8 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
