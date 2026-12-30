"""One opportunity for HSPA8 Arg469 monomethylation.

Q9NVM4 RHEA:48100. Human HCT116 proteomics and recombinant HSPA8
experiments in doi:10.1038/s41467-020-16271-z Fig 4 support PRMT7
access in the open ATP-bound state. Use this direct substrate without
assigning Sm symmetric dimethylation to PRMT7. Rapid SAM and SAH
exchange follows l04_prmt5. No extra ATP hydrolysis for methyl transfer.

Supply an optional unmethylated HSPA8:ATP cohort, accounting for one
chaperone and one bound ATP per input. Compare 0.1 vs 1 U PRMT7.
Track SAH and SAM availability for Sm processing. Both forms return
to the same HSPA8 pool after one assumed ATPase cycle and exchange.
Ignore any functional effect of the mark. Count both intermediates in
HSPA8 and adenylate totals and one SAH per marked molecule. No reuse
of the mixed free pool as fresh substrate.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_lamp2a import hspa8
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l10_exchange import adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChaperoneMethylation(Component):
    source = (
        "Q9NVM4. Borrow PRMT5 1/T transfer at 1 U enzyme and 4 U "
        "donor, Hikeshi 1 T ATPase delay and 2/T mobilization limit. "
        "Assume rapid ADP release. Water and proton bookkeeping implicit."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(plain, capacity=ceiling * plain, grant=proportional)
    transfer = cycle(rate=activity * enzyme * donor * plain,
                     per_cycle=[move(1, plain, marked), move(1, donor, spent)], publish_extent=True)
    exit_plain = cycle(rate=release * plain,
                       per_cycle=[move(1, plain, free), form(1, adp), form(1, phosphate)])
    exit_marked = cycle(rate=release * marked,
                        per_cycle=[move(1, marked, free), form(1, adp), form(1, phosphate)],
                        publish_extent=True)


active = cell.stock(cytosol, "active_prmt7", U)
plain = cell.stock(cytosol, "open_hspa8_atp_r469", U)
marked = cell.stock(cytosol, "open_hspa8_atp_r469mma", U)
route = ChaperoneMethylation(enzyme=active, donor=sam, spent=sah, plain=plain, marked=marked,
                             free=hspa8, adp=adp_c, phosphate=phosphate_c)
# PRMT7 forms a 2-chain enzyme. Mature PRMT7 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
prmt7_assembly = homomer(
    "PRMT7", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q9NVM4 (PRMT7), RHEA:48100, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(prmt7_assembly.chain, 0.1 * U / T, source="Effective production of active cytosolic PRMT7."),
    degradation(active, 0.1 / T, source="Borrow PRMT5 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, plain: 0 * U, marked: 0 * U}
parts = (*parts, *prmt7_assembly.parts)
start.update(prmt7_assembly.start)
