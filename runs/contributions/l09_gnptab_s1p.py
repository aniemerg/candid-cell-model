"""Site-1 protease cuts the GNPTAB precursor, which is what makes M6P tags.

Q3T906, PMID 21719679 (Marschner et al. 2011, Science): cleavage of the
membrane-bound alpha/beta-subunit precursor of the hexameric
N-acetylglucosamine-1-phosphotransferase by an unknown protease is required
for catalytic activity, and that protease is site-1 protease, the same one
that activates the sterol regulatory element-binding proteins. Cells without
S1P failed to activate the precursor and showed a mucolipidosis II-like
phenotype, so S1P takes part in lysosome biogenesis. The GO row gives
lysosome organization from that study.

l09_gnptab marked high-mannose IDS with GlcNAc-1-phosphate using a site pool
that appeared at a fixed effective rate, which lumped this activation.
Resolve it: the alpha/beta precursor is born here and the active Golgi S1P of
l07_srebp1_release cuts it into the active site cohort. That file keeps the
protease, its supply and its loss; l09_gnptab keeps the sites and their loss.

So the enzyme that lets lysosomal hydrolases be tagged now depends on the
same protease as SREBP processing, and a precursor or protease shortfall
reaches the M6P tag, NAGPA uncovering and hydrolase delivery. Comparing S1P
inputs now moves both the LDLR message and lysosomal enzyme targeting.

The gamma subunit of l11_gnptg stays implicit in one site equivalent, as
l09_gnptab already assumed, and the alpha and beta chains are counted
together, since one cut separates them. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l07_srebp1_release import s1p
from runs.contributions.l09_gnptab import active
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class PrecursorActivation(Component):
    source = (
        "PMID 21719679 for the protease, the requirement and the direction. "
        "No rate is reported. Reuse the 1/(U T) cleavage of SREBP1 by the "
        "same protease in l07_srebp1_release, so at 1 U protease a precursor "
        "is cut in about 1 T. One cut per site equivalent: the alpha and "
        "beta chains stay in one unit and the two copies of each in the "
        "hexamer are not resolved. The protease is read and retained."
    )
    protease: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=cleavage * protease * precursor,
                per_cycle=[move(1, precursor, sites)], publish_extent=True)


precursor = golgi_stock("gnptab_alpha_beta_precursor")
# The sites keep their declaration, starting amount, policy and loss in
# l09_gnptab, and the protease everything of its own in l07_srebp1_release.
parts: tuple[Component, ...] = (
    PrecursorActivation(protease=s1p, precursor=precursor,
                        sites=active).named("l09_s1p_activates_gnptab"),
    Access(pool=precursor).named("l09_gnptab_precursor_access"),
    synthesis(precursor, 0.1 * U / T, source=(
        "Take over the effective supply that l09_gnptab gave the active "
        "sites, so the cohort has one birth and the same 0.1 U/T enters it, "
        "now as uncut precursor."
    )),
)
# One alpha/beta unit per precursor and per active site equivalent, with the
# 0.1 U precursor balancing the 1/T cleavage against that supply.
start: dict[Stock, Quantity] = {precursor: 0.1 * U}
