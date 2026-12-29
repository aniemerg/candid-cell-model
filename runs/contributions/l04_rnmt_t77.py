"""OPM-P14635-O43148. PMCID PMC4781437 Fig 3F-G reports >2.5-fold
activity after CDK1-cyclin B1 treatment of RNMT in vitro. Borrow 2.5
as a conservative relative multiplier on RNMT-RAM. Assume a mitotic
pulse with reversible nuclear kinase accumulation and rapid ATP exchange.
Cytosolic kinase remains available to IRP2. No phosphorylation by cyclin
alone. Assume negligible dephosphorylation over this pulse and removal
of phosphate with retired protein. No sustained G1 timing inferred.

Compare matched guanylated precursors and SAM with 0 vs 1 U assembled
kinase for DXO removal and CMTR1 substrate. Count both kinase locations,
both RNMT states with existing production and equal loss, one phosphate
per marked complex and one SAH per cap formed by either route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l01_rnmt as cap, l06_ireb2 as mitotic, l10_exchange as energy
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class MitoticCapping(Component):
    source = "Assume 1 T shuttling each way and borrow IRP2 unit-pool modification in 1 T."
    pair: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    exchange = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    relative = parameter(2.5, nonnegative=True)
    enter = flow(source=pair, target=nuclear, rate=exchange * pair)
    leave = flow(source=nuclear, target=pair, rate=exchange * nuclear)
    modify = cycle(rate=activity * nuclear * basal * atp,
                   per_cycle=[move(1, basal, marked), move(1, atp, adp)], publish_extent=True)
    methylate = cycle(
        rate=relative * cap.writer.activity * marked * donor * precursor,
        per_cycle=[move(1, precursor, product), spend(1, donor), form(1, spent)],
        publish_extent=True,
    )


pair = cell.stock(nucleus, "mitotic_ccnb1_cdk1", U)
marked = cell.stock(nucleus, "rnmt_pt77_ram", U)
parts: tuple[Component, ...] = (
    Access(pool=mitotic.pair).named("mitotic_cdk1_pair_access"),
    Access(pool=cap.active).named("rnmt_ram_access"),
    MitoticCapping(pair=mitotic.pair, nuclear=pair, basal=cap.active, marked=marked,
                   precursor=cap.precursor, product=cap.cap0, donor=cap.sam, spent=cap.sah,
                   atp=energy.atp_c, adp=energy.adp_c),
    degradation(marked, 0.1 / T, source="Match 10 T unmodified RNMT-RAM lifetime."),
)
start: dict[Stock, Quantity] = {pair: 0 * U, marked: 0 * U}
