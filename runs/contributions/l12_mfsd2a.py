"""Q8NA29 GO:0005324 ISS 548411. PMID 24828044 cell uptake assays
distinguish sodium-dependent long-chain LPC transport from free fatty
acid uptake. Use LPC-palmitate to match the PNPLA6 1-acyl cohort.
PMC4850279 supports the human transporter assignment.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l12_pnpla6 import lpc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LpcUptake(Component):
    source = (
        "Short inward drive. Assume one sodium per lipid for bookkeeping "
        "and a 1 T uptake time at 3 U external Na and 1 U transporter. "
        "Allow another 2 T mean delay to reach the ER-accessible pool "
        "through unresolved intracellular transfer. No lipid cleavage en route."
    )
    active: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    transport = parameter((1 / 3) / (U * U * T), nonnegative=True)
    redistribution = parameter(0.5 / T, nonnegative=True)
    import_lpc = cycle(rate=transport * active * outer * outside,
                       per_cycle=[move(1, outer, inner), move(1, outside, inside)],
                       publish_extent=True)
    distribute = flow(source=inner, target=accessible, rate=redistribution * inner)


active = cell.stock(cytosol, "surface_mfsd2a", U)
outer = cell.stock(cytosol, "outer_lpc_palmitate", U)
inner = cell.stock(cytosol, "inner_lpc_palmitate", U)
uptake = LpcUptake(active=active, outer=outer, inner=inner, accessible=lpc,
                   outside=sodium_out, inside=sodium_in)
supply = synthesis(active, 0.1 * U / T, source="Assume surface arrival balances one active U.")
loss = degradation(active, 0.1 / T, source="Assume surface lifetime ten times uptake time.")
parts: tuple[Component, ...] = (uptake, supply, loss)
# Optional external pulse. Internal arrivals can be reacylated or hydrolyzed.
start: dict[Stock, Quantity] = {active: 1 * U, outer: 0 * U, inner: 0 * U}
