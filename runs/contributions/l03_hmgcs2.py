"""P54868 RHEA:10188. PMID 23751782, recombinant human HMGCS2
functional study, acetyl-CoA apparent Km 87.3 micromolar. Select a
ketogenic matrix pulse using existing AUH-pathway HMGCL. Keep the
ER-associated lyase and cytosolic mevalonate chemistry separate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_pdk4 import acetyl_coa, coa
from runs.contributions.l06_auh import hmg
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_oxct2 import acetoacetyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KetogenicCondensation(Component):
    source = (
        "For acetyl-CoA assume a local sensitivity scale of 100 "
        "micromolar/U, yielding 0.873 U. Assume separable saturation "
        "with unit half point for acetoacetyl-CoA and borrow ACAT1 "
        "maximal rate of 1/T. Cap combined substrate withdrawal at "
        "2/T. Buffer water and protons."
    )
    enzyme: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    half = parameter(0.873 * U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(acceptor, capacity=limit * acceptor, grant=proportional)
    condense = cycle(
        rate=turnover * enzyme * acetyl / (half + acetyl) * acceptor / (1 * U + acceptor),
        per_cycle=[spend(1, acetyl), spend(1, acceptor), form(1, product), form(1, free)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_hmgcs2", U)
route = KetogenicCondensation(enzyme=active, acetyl=acetyl_coa, acceptor=acetoacetyl,
                              product=hmg, free=coa)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional ketogenic cohort."),
    degradation(active, 0.1 / T, source="Borrow HMGCL mean lifetime 10 T."),
    # Loss above and the SIRT5-reversible succinylation in l03b_sirt5_hmgcs2
    # both draw on the active enzyme, so the owner carries one policy.
    Access(pool=active).named("active_hmgcs2_access"),
)
# With OXCT2 absent, compare unit HMGCS2 vs none during C4 oxidation.
# Each completed HMGCS2-HMGCL pair returns its acetyl-CoA and releases
# acetoacetate plus free CoA instead of two acetyl-CoA via thiolysis.
start: dict[Stock, Quantity] = {active: 0 * U}
