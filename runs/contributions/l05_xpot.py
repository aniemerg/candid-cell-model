"""Reactome R-HSA-6785478. PMID 9660920 supports RanGTP-dependent
XPOT binding and rate-limiting export in Xenopus oocytes. Assume
other folding and splicing requirements met for the tracked cohort.
Use one XPOT and one precharged Ran per cargo. At 1 U partners use
1/T capture and transit. Collapse pore passage, RanGAP hydrolysis
and XPOT return. Buffer water. Finite Ran supply until GDP recycling.

Assign an illustrative 2% of arriving molecules to initiator tRNA
awaiting KEOPS, retaining other species in bulk. This split represents
input composition, not template conversion or XPOT selectivity."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions.l05_elac2 import extended
from runs.contributions.l05_keops import substrate
from runs.contributions.l10_nak import phosphate_c


class ExportinT(Component):
    source = __doc__
    receptor: Stock = reads_amount(U)
    ran_gtp: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ran_gdp: Stock = reads_amount(U)
    arrivals: Stock = reads_amount(U)
    bulk: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    sorting = parameter(1 / T, nonnegative=True)
    fraction = parameter(0.02, within=(0, 1))
    access = share(arrivals, capacity=sorting * arrivals, grant=proportional)
    load = cycle(rate=binding * extended * receptor * ran_gtp,
                 per_cycle=[spend(1, extended), spend(1, receptor), spend(1, ran_gtp),
                            form(1, bound)])
    deliver = cycle(rate=transit * bound,
                    per_cycle=[spend(1, bound), form(1, receptor), form(1, ran_gdp),
                               form(1, phosphate), form(1, arrivals)], publish_extent=True)
    initiator = flow(source=arrivals, target=substrate, rate=sorting * fraction * arrivals)
    remainder = flow(source=arrivals, target=bulk, rate=sorting * (1 - fraction) * arrivals)


receptor = cell.stock(nucleus, "free_xpot", U)
ran_gtp = cell.stock(nucleus, "ran_gtp", U)
bound = cell.stock(nucleus, "xpot_ran_gtp_trna", U)
ran_gdp = cell.stock(cytosol, "ran_gdp", U)
arrivals = cell.stock(cytosol, "trna_xpot_arrivals", U)
bulk = cell.stock(cytosol, "exported_noninitiator_trna", U)
reaction = ExportinT(
    receptor=receptor,
    ran_gtp=ran_gtp,
    bound=bound,
    ran_gdp=ran_gdp,
    arrivals=arrivals,
    bulk=bulk,
    extended=extended,
    substrate=substrate,
    phosphate=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    receptor: 1 * U,
    ran_gtp: 1 * U,
    bound: 0 * U,
    ran_gdp: 0 * U,
    arrivals: 0 * U,
    bulk: 0 * U,
}
