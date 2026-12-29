"""R-HSA-8959462, SAMD8 transfers a phosphatidyl head group from PE onto
C16 dihydroceramide. This cell makes that dihydroceramide (l01_kdsr) and
desaturates it (l01_degs2), and it moves phosphoethanolamine from the
same ER luminal PE in GPI anchor synthesis (l12_pigg), but the
sphingomyelin-synthase-related transfer between the two was missing.

What limits the step: the ER luminal PE donor, which the GPI
ethanolamine-phosphate transfers also spend, and the dihydroceramide,
which DEGS1 and DEGS2 desaturate to ceramide; both pools get their one
policy with this change. How the product is used next: the
diacylglycerol released joins the ER pool that PIGG also fills and that
CEPT1 draws on to make phosphatidylcholine (l12_cept1), so this transfer
feeds the Kennedy pathway; the ceramide phosphoethanolamine it makes is
not consumed by anything in this cell yet, which is a gap, not a zero.
The cell has no sphingomyelin synthase on this substrate either, so
SAMD8 does not compete with one here.

The enzyme is supplied at zero by default, so the dihydroceramide and
PE comparisons already in this cell are unchanged until a cohort is
supplied. Whether human SAMD8 is catalytically productive or acts mainly
as a ceramide sensor is unsettled, which is the main caveat.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_kdsr import lipid
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_pigg import dag, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PhosphatidylTransfer(Component):
    source = (
        "R-HSA-8959462 with PMID 31067435, 19506037 and 28120887 as "
        "its references, as recalled and not re-read here: SAMD8, the "
        "sphingomyelin-synthase-related protein, makes ceramide "
        "phosphoethanolamine from PE and ceramide in the ER, with the "
        "dihydro species among its substrates, and it is also "
        "described as a ceramide sensor. No rate is reported. "
        "Borrowed: the 1 T transfer at unit inputs that l12_pigg and "
        "l12_cept1 use for head-group transfers in the same "
        "compartment, written as 1/(U U T). Assumed: one PE and one "
        "ceramide per product with one diacylglycerol released, the "
        "enzyme retained, and the luminal orientation those modules "
        "assume for the ER pools."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * donor * acceptor,
                     per_cycle=[spend(1, donor), spend(1, acceptor), form(1, product),
                                form(1, released)],
                     publish_extent=True)


# Owned here: active SAMD8 and the ceramide phosphoethanolamine. The PE
# donor and the diacylglycerol keep their owner (l12_pigg), where the
# donor policy is added with this change, and the dihydroceramide keeps
# l01_kdsr, where its policy is added too.
active = cell.stock(cytosol, "er_active_samd8", U)
product = cell.stock(cytosol, "er_c16_dihydroceramide_phosphoethanolamine", U)
parts: tuple[Component, ...] = (
    PhosphatidylTransfer(enzyme=active, donor=donor, acceptor=lipid, product=product,
                         released=dag).named("l06_samd8_phosphatidyl_transfer"),
    Access(pool=active).named("l06_samd8_active_access"),
    synthesis(active, 0 * U / T, source="Optional ER SAMD8 cohort. This cell makes none by default."),
    degradation(active, 0.05 / T, source="Borrow the 20 T ER lifetime used for DEGS2 and LPEAT2."),
)
start: dict[Stock, Quantity] = {active: 0 * U, product: 0 * U}
