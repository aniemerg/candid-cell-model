"""Netrin-occupied DSCAM pairs with UNC5C and takes it off the microtubule lattice.

UPB-O60469-O95185 (UniProtKB 2026_04, O60469 SUBUNIT). PMID 22685302
(Purohit 2012, J Biol Chem 287:27126; primary cortical neurons,
postnatal cerebellar granule cells and external granule layer cells).
DSCAM interacts with UNC5C and netrin-1 stimulates the interaction.
Netrin-1 raises tyrosine phosphorylation of DSCAM, UNC5C, FAK, Fyn and
PAK1 and promotes their complex with DSCAM. Inhibiting Src family
kinases reduces the DSCAM:UNC5C interaction. Knocking down either
receptor suppresses netrin-induced growth cone collapse, and DSCAM
knockdown lowers netrin-induced UNC5C and Fyn phosphorylation.

The cell already has both receptors with netrin: l01_dscam relays
netrin-occupied DSCAM to PAK1, and l01_tubb3 couples free UNC5C to
the TUBB3 lattice until netrin uncouples it. Join them. Netrin-bound
DSCAM captures one surface UNC5C. The paired UNC5C cannot attach to
the lattice, so more bare lattice is left for tau, which is this
cell's reading of the cytoskeletal response. The paired DSCAM keeps
relaying to PAK1 at the l01_dscam rate, since PAK1 stays in the
complex. No extra gain is added.

Reconcile locations: the listed secreted DSCAM is the short isoform.
The full-length receptor at the surface is used, with UNC5C in the
same membrane. Src family kinase activity is taken as permissive and
is not a stock here. Fyn and FAK phosphorylation and growth cone
collapse itself are not modeled.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_dscam import adp_c, atp_c, occupied, pak, resting
from runs.contributions.l01_tubb3 import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RepulsiveCoreceptor(Component):
    source = (
        "PMID 22685302, direction only. Assumed: one UNC5C per "
        "netrin-occupied DSCAM with the netrin of that DSCAM retained, "
        "1/(U T) capture and 2 T residence as for either receptor "
        "with netrin. Pairing needs the ligand, the limiting case of "
        "the reported stimulation. The PAK1 relay borrows the "
        "1/(U^2 T) and one ATP of l01_dscam."
    )
    liganded: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    relay = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=bind * liganded * partner,
                     per_cycle=[move(1, liganded, joint), spend(1, partner)], publish_extent=True)
    separate = cycle(rate=off * joint, per_cycle=[move(1, joint, liganded), form(1, partner)])
    recover = cycle(rate=relay * joint * resting * atp,
                    per_cycle=[move(1, resting, competent), move(1, atp, adp)],
                    publish_extent=True)


joint = cell.stock(cytosol, "dscam_ntn1_unc5c", U)
# Occupied DSCAM, surface UNC5C and resting PAK1 keep the policies in
# l01_dscam and l01_tubb3. The joint state is drawn by one component.
parts: tuple[Component, ...] = (
    RepulsiveCoreceptor(liganded=occupied, partner=receptor, joint=joint, resting=resting,
                        competent=pak, atp=atp_c, adp=adp_c).named("l12b_dscam_unc5c_coreceptor"),
)
# Compare lattice-attached UNC5C, tau loading and competent PAK1 at equal
# netrin as DSCAM or UNC5C varies. Count joint in the DSCAM, UNC5C and
# netrin totals. Nothing forms without netrin.
start: dict[Stock, Quantity] = {joint: 0 * U}
