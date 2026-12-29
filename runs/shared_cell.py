"""One illustrative nuclear inventory, two PRC2 variants and one chromatin pool.

Run with python -m runs.shared_cell. U and T are arbitrary units.
The identities come from Q92800 and Complex Portal CPX-2320 / CPX-2329.
Coexistence, shared material, stoichiometry, allocation and rates are assumptions.
No measurements, cell type, genomic locations or expression outcomes are implied.
"""

from cellmodel import (
    Approximate, Cell, Component, Known, Quantity, Stock, T, U, compose,
    parameter, proportional, reads_amount, run, share,
)
from runs.prc2_assembly import VariantAssembly
from runs.prc2_sites import SiteAccess, VariantMarking


class PartnerAccess(Component):
    """An illustrative ceiling on combined use of the free common sets."""

    source = "Scale simultaneous requests in proportion to demand if the budget binds."
    available: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    sharing = share(available, capacity=ceiling * available, grant=proportional)


cell = Cell("cell", source="SC01, one hypothetical inventory in abstract units")
nucleus = cell.subject("nucleus", "compartment")

# R03-A-069-Q92800 and R03-C-069-Q92800 refer to the same free EZH1 here.
# Q92800 rows 587893 and 587866 support membership and activity respectively.
free1 = cell.stock(nucleus, "free_ezh1", U)
free2 = cell.stock(nucleus, "free_ezh2", U)
shared = cell.stock(nucleus, "common_partner_sets", U)
specific1 = cell.stock(nucleus, "free_Q9Y483", U)
specific2 = cell.stock(nucleus, "free_Q5T6S3", U)
bound1 = cell.stock(nucleus, "ezh1_prc2", U)
bound2 = cell.stock(nucleus, "ezh2_prc2", U)
unmarked = cell.stock(nucleus, "h3k27_unmarked", U)
marked = cell.stock(nucleus, "h3k27_methylated", U)

assembly1 = VariantAssembly(
    free=free1, shared=shared, specific=specific1, assembled=bound1,
).named("assemble_2320")
assembly2 = VariantAssembly(
    free=free2, shared=shared, specific=specific2, assembled=bound2,
).named("assemble_2329")
mark1 = VariantMarking(catalyst=bound1, unmarked=unmarked, marked=marked).named("mark_2320")
mark2 = VariantMarking(catalyst=bound2, unmarked=unmarked, marked=marked).named("mark_2329")
partners = PartnerAccess(available=shared)
sites = SiteAccess(unmarked=unmarked)
model = compose(cell, assembly1, assembly2, mark1, mark2, partners, sites)

# Each comparison below changes one input and keeps both writers in the model.
both = run(
    model, label="Both",
    start={
        free1: 1 * U, free2: 1 * U, shared: 1 * U,
        specific1: 1 * U, specific2: 1 * U,
        bound1: 0 * U, bound2: 0 * U,
        unmarked: 4 * U, marked: 0 * U,
    },
    until=4 * T,
)
first_only = both.changing({free2: 0 * U}, label="EZH1 only")
second_only = both.changing({free1: 0 * U}, label="EZH2 only")
second_inactive = both.with_parameters(
    {mark2.activity: 0 / (U * T)}, label="Both, writer 2 off",
)


def main() -> None:
    print("Illustrative stocks and cumulative marks (U), time (T)")
    print(f"{'Scenario':<19} {'T':>2}  {'Free sets':>10} {'CPX-2320':>10} {'CPX-2329':>10}"
          f" {'By 2320':>10} {'By 2329':>10} {'Marked':>10}")
    columns = (shared, bound1, bound2, mark1.methylate.total, mark2.methylate.total, marked)
    for plan in (first_only, second_only, both, second_inactive):
        result = plan.execute()
        if result.status != "settled":
            raise RuntimeError(f"{plan.label} ended with status {result.status}")
        for t in (0, 1, 2, 4):
            row = []
            for key in columns:
                answer = result.value(key, at=t * T)
                if not isinstance(answer, (Known, Approximate)) or not isinstance(answer.value, Quantity):
                    raise ValueError(f"{key} at {t} T gave {answer}")
                row.append(f"{float(answer.value.value):10.4f}")
            print(f"{plan.label:<19} {t:2}  " + " ".join(row))


if __name__ == "__main__":
    main()
