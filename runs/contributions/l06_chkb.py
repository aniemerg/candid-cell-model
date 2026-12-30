"""Compare 1 U choline with and without a 1 U ethanolamine pulse.

Both reactions share one active CHKB cohort and cytosolic ATP. Each
precursor formed adds one ADP to the pool available to pyruvate kinase.
Neither phosphobase represents finished membrane phospholipid.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HeadgroupKinase(Component):
    source = (
        "Q9Y259 rows 767616 and 767621 (IDA), PMID 19915674. Both "
        "activities occur in extracts. Intact cells favor ethanolamine "
        "output from beta dimers. Assume competitive binding with twice "
        "the effective weight for ethanolamine, a sensitivity assumption "
        "rather than measured affinity. Use a common 1 U choline scale, "
        "buffered Mg and linear ATP response, 1/T maximum per active "
        "dimer at 1 U ATP."
    )
    enzyme: Stock = reads_amount(U)
    cho: Stock = reads_amount(U)
    etn: Stock = reads_amount(U)
    pcho: Stock = reads_amount(U)
    petn: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    phosphorylate_cho = cycle(
        rate=activity * enzyme * atp * cho / (1 * U + cho + 2 * etn),
        per_cycle=[spend(1, cho), spend(1, atp), form(1, pcho), form(1, adp)],
        publish_extent=True,
    )
    phosphorylate_etn = cycle(
        rate=activity * enzyme * atp * (2 * etn) / (1 * U + cho + 2 * etn),
        per_cycle=[spend(1, etn), spend(1, atp), form(1, petn), form(1, adp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_chkb_dimer", U)
choline = cell.stock(cytosol, "choline", U)
ethanolamine = cell.stock(cytosol, "ethanolamine", U)
phosphocholine = cell.stock(cytosol, "phosphocholine", U)
phosphoethanolamine = cell.stock(cytosol, "phosphoethanolamine", U)
reaction = HeadgroupKinase(
    enzyme=active, cho=choline, etn=ethanolamine, pcho=phosphocholine,
    petn=phosphoethanolamine, atp=atp_c, adp=adp_c,
)
# CHKB forms a 2-chain enzyme. Mature CHKB counts particles.
# Scale the nominal particle supply by its number of chains.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
chkb_assembly = homomer(
    "CHKB", cytosol, active, ((1, 1, 2),),
    particles=True, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q9Y259 (CHKB), RHEA:12837. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(chkb_assembly.chain, 2 * (0.025 * U / T), source="Balance assumed 0.5 U active dimer.")
loss = degradation(active, 0.05 / T, source="Borrow synthetic AARS1 lifetime of 20 T.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {
    active: 0.5 * U, choline: 0 * U, ethanolamine: 0 * U,
    phosphocholine: 0 * U, phosphoethanolamine: 0 * U,
}
parts = (*parts, *chkb_assembly.parts)
start.update(chkb_assembly.start)
