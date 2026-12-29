"""P18206 vinculin protects force-open alpha-catenin at E-cadherin.

PMID 9700171 and doi:10.1038/ncomms5525. Magnetic tweezers on
single alpha-catenin molecules show reversible opening near 5 pN
and 1:1 vinculin head binding that blocks refolding. Use existing
strong contacts as a proxy for accessible domains. Supply binding-
competent vinculin equivalents. No conversion of force or nanomolar
affinity to model units. Keep this cohort fixed over brief relaxation.

After a matched load pulse compare return to weak contacts and
CTNNA1 availability for homodimers. Each protected contact retains
one VCL, CTNNA1, CDH1, CTNNB1 and p120. Preserve the existing
nondepleting filament approximation. Hepatocyte protein lifetime
does not determine junctional release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cdh1_actin import strong
from runs.expression_inventory import cytosol
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class VinculinContact(Component):
    source = (
        "Assume 1 T capture at unit VCL, 10 T residence matching the "
        "strong contact relaxation time and 2/T shared contact access. "
        "Require VCL release before relaxation."
    )
    contact: Stock = reads_amount(U)
    vinculin: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(contact, capacity=limit * contact, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=capture * contact * vinculin,
                 per_cycle=[move(1, contact, protected), spend(1, vinculin)], publish_extent=True)
    leave = cycle(rate=release * protected,
                  per_cycle=[move(1, protected, contact), form(1, vinculin)])


free = cell.stock(cytosol, "competent_vinculin", U)
protected = cell.stock(cytosol, "vinculin_cdh1_catenins_strong", U)
# Several components spend this pool: the contact below, l01_pxn_vcl,
# l01_tln1, l01_synm, l06_jup_vcl and the calpain cleavage in
# l05b_capn2_vcl, which destroys rather than returns it. One policy,
# kept with the declaration.
parts: tuple[Component, ...] = (
    VinculinContact(contact=strong, vinculin=free, protected=protected),
    Access(pool=free).named("competent_vinculin_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, protected: 0 * U}
