"""R-HSA-8952382. PMID 19808967 reports RUNX3 binding, tagging
and cytoplasmic redistribution by MDM2 in cell experiments.
Select soluble RUNX3 and unsumoylated intact nuclear MDM2. Assume
export follows commitment and MDM2 returns before transport.
Compare MDM2 availability to ARF and p53 at fixed proteasome supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_arf import mdm
from runs.contributions.l09_fem1a import Recognition
from runs.contributions.l09_spop import nuclear_donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Runx3Selection(Recognition):
    source = (
        "One RUNX3 per MDM2 unit, 1 T capture and tagging at unit "
        "partners, 0.5/T escape as for FEM1A. One donor package pools "
        "the chain without allocating individual acceptor lysines."
    )


class Runx3Transit(Component):
    source = "Assume effective 1 T redistribution with permissive carrier and nucleotide supply."
    tagged: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    export = flow(source=tagged, target=outside, rate=transit * tagged, publish_total=True)


client, bound, tagged = (cell.stock(nucleus, key, U) for key in (
    "available_runx3", "mdm2_runx3", "tagged_runx3"))
outside, busy, products = (cell.stock(cytosol, key, U) for key in (
    "exported_tagged_runx3", "proteasome_runx3", "runx3_peptide_equivalents"))
parts: tuple[Component, ...] = (
    Runx3Selection(free=mdm, client=client, complexed=bound, donor=nuclear_donor, tagged=tagged),
    Access(pool=bound).named("mdm2_runx3_access"),
    # Free RUNX3 is drawn by MDM2 selection, by the NOTCH1 coactivator
    # contacts in l07_runx3_hes1, by the beta-catenin and TCF7L2
    # capture in l07_runx3_ccnd1 and by the p300 contact in
    # l07_runx3_ep300_ccnd1. Its one policy sits here.
    Access(pool=client).named("available_runx3_access"),
    Runx3Transit(tagged=tagged, outside=outside),
    Delivery(extracted=outside, available=free, occupied=busy).named("deliver_runx3"),
    Process(bound=busy, free=free, products=products).named("process_runx3"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (client, bound, tagged, outside, busy, products)}
