"""GP-P20132-0042866. SDS sites take pyridoxal phosphate before they work.

PMID 15689518 is the primary evidence behind the SDS annotations for
pyruvate biosynthesis and, from the same study, pyridoxal phosphate
binding. The abstract was not re-read here, so no rate is taken from
it: this change uses the cofactor dependence only.

l10_sds counts PLP-loaded SDS sites and lets serine and threonine
compete for them with their measured apparent Km values, but the sites
were supplied already loaded, so vitamin B6 status could not reach
them. Here an optional cohort of apo sites takes one PLP each from the
cytosolic pool that PNPO fills in l02_pnpo and then joins those active
sites. Sites that find no cofactor are cleared.

Another component sees serine-derived pyruvate and the 2-oxobutanoate
that reaches CTH depend on PLP supply, and SDS compete for that PLP
with ALT1 site assembly in l02_pnpo, the GABA transaminase of l01_abat,
BCAT2 and the phosphatase of l09_phospho2. The hepatic SDS cohort is
optional and starts empty in l10_sds, so the default cell is unchanged
and the apo cohort starts empty too. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_pnpo import plp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_sds import sds
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CofactorLoading(Component):
    source = (
        "Assumed. Borrow the 1/(U T) apo loading slope that l02_pnpo "
        "uses for ALT1 sites, with one PLP per site retained until the "
        "protein is retired. No measured loading rate for SDS."
    )
    apo: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=loading * apo * cofactor,
                 per_cycle=[move(1, apo, holo), spend(1, cofactor)], publish_extent=True)


apo = cell.stock(cytosol, "apo_sds_sites", U)
parts: tuple[Component, ...] = (
    CofactorLoading(apo=apo, cofactor=plp, holo=sds).named("l03_sds_plp_loading"),
    Access(pool=apo).named("l03_apo_sds_site_access"),
    synthesis(apo, 0 * U / T, source="Optional hepatic cohort of cofactor-free SDS sites."),
    degradation(
        apo, 0.02 / T,
        source=(
            "Assume cofactor-free sites share the 50 T lifetime l10_sds "
            "borrows from SDSL for loaded sites. No measured apo value."
        ),
    ),
)
# Cytosolic PLP keeps its policy in l09_phospho2 and loaded sites their
# supply and loss in l10_sds. Illustrative: pulse apo sites with serine
# and threonine present and vary PNPO output.
start: dict[Stock, Quantity] = {apo: 0 * U}
