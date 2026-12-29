"""P49821 RHEA:29091 PMID 28844695. One NDUFV1 per complex I.
Only assembled enzyme in l10_complex_i oxidizes NADH and Q with
four gradient equivalents per NADH. Here provision the extra ND1
pulse route, leaving existing background complex supply intact.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_ndufs2 import rest
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ComplementarySet(Component):
    source = (
        "PMC3839705 supports FMN and iron-sulfur occupancy in NDUFV1. "
        "Assume mature, loaded V1 and finite complementary sets including "
        "NDUFV2 and NDUFS1. Match the NDUFS2 unit association time. "
        "Count availability for assembly, without specifying docking order."
    )
    loaded: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    allocate = cycle(
        rate=joining * loaded * partners,
        per_cycle=[spend(1, loaded), spend(1, partners), form(1, complete)], publish_extent=True,
    )


loaded = cell.stock(matrix, "fmn_fes_loaded_ndufv1", U)
partners = cell.stock(matrix, "complementary_sets_before_ndufv1", U)
allocate = ComplementarySet(loaded=loaded, partners=partners, complete=rest)
# Closed short pulse. PMID 29449567 Data 2 row 2973 hepatocyte
# half-lives 109.271 and 114.417 h pool free and assembled forms.
# Avoid transferring them to free V1 or repeating assembled loss.
# With Q/ND1 available, compare 0 vs 1 U loaded V1 per partner.
# Each extra set sequesters one V1 through eventual core retirement.
# The unaided join here and the NDUFAF2 route in l02_ndufaf2 both draw
# on loaded V1 and on the waiting sets.
parts: tuple[Component, ...] = (
    allocate,
    Access(pool=loaded).named("loaded_ndufv1_access"),
    Access(pool=partners).named("sets_before_ndufv1_access"),
)
start: dict[Stock, Quantity] = {loaded: 0 * U, partners: 0 * U}
