"""Cap-adjacent methylation can precede or miss nuclear export.

Q9H4Z3 GO:0016422. Human PCIF1 studies (PMIDs 31279659, 31279658)
motivate distinguishing the first transcribed Am from internal adenosines.
Supply a capped, Am-first cohort only. Preserve the negative GO:0006417
annotation (IDA 685174) and differing translation results by counting
exported chemical states without changing ribosome initiation. One SAM
donates the methyl group. No additional ATP or cap synthesis is charged.

Assume export independent of this mark and carrier capacity buffered for
this optional cohort. At four U donor and 0.25 U enzyme assume methylation
and export both have a nominal 1/T hazard as in the WMM example.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l07_kmt2a as pool
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CapMethylation(Component):
    source = "Q9H4Z3. Am and m6Am compete only through the finite nuclear residence interval."
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    plain_out: Stock = reads_amount(U)
    marked_out: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(substrate, capacity=ceiling * substrate, grant=proportional)
    write = cycle(
        rate=activity * active * substrate * sam,
        per_cycle=[spend(1, substrate), spend(1, sam), form(1, modified), form(1, sah)],
        publish_extent=True,
    )
    bypass = flow(source=substrate, target=plain_out, rate=transit * substrate)
    export = flow(source=modified, target=marked_out, rate=transit * modified)


active = cell.stock(nucleus, "active_pcif1", U)
am = cell.stock(nucleus, "cap_first_am", U)
m6am = cell.stock(nucleus, "cap_first_m6am", U)
# Cargo at the cytoplasmic pore face still needs DDX19B release.
plain_pore = cell.stock(cytosol, "cap_am_at_pore", U)
marked_pore = cell.stock(cytosol, "cap_m6am_at_pore", U)
plain = cell.stock(cytosol, "cap_first_am", U)
marked = cell.stock(cytosol, "cap_first_m6am", U)
writer = CapMethylation(
    active=active, substrate=am, modified=m6am, sam=pool.sam, sah=pool.sah,
    plain_out=plain_pore, marked_out=marked_pore,
)
parts: tuple[Component, ...] = (
    writer,
    synthesis(active, 0.025 * U / T, source="Assume effective nuclear PCIF1 supply."),
    degradation(active, 0.1 / T, source="Use the WMM renewal timescale."),
)
start: dict[Stock, Quantity] = {plain_pore: 0 * U, marked_pore: 0 * U, active: 0.25 * U, am: 0 * U, m6am: 0 * U, plain: 0 * U, marked: 0 * U}
