"""R-HSA-9024983. ALOX12 epoxide synthase step of the maresin route.

Compare 13S,14S-epoxy-DHA and maresin 2 output at equal free DHA while
varying GPX1 or GSH, and arachidonate conversion in l11_alox12 at equal
enzyme. One ALOX12 pool makes 14(S)-HpDHA from free DHA and O2
(R-HSA-9020274) and dehydrates it to the 13S,14S-epoxide. The peroxide
is the limiting input: GPX1 reduces it to 14(S)-HDHA with two GSH, and
the peroxide itself slows epoxidation allosterically. EPHX2 hydrolase
sites open the epoxide to maresin 2. Water is buffered. Each DHA chain
is counted once across acid, peroxides, alcohol, epoxide and diols.

Free DHA starts empty and has no modeled source. Release from sn-2 DHA
phospholipid is absent, so the route is a conditional pulse like the
ALOX12 cohort itself. l11_alox12 owns the free DHA stock, its start and
its policy, because its arachidonate law reads DHA as the competing
substrate of the same site. Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ephx2 import active as ephx2
from runs.contributions.l06_alox15 import gpx1, gsh, gssg, oxygen
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_alox12 import acid as arachidonate, dha, enzyme as alox12
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MaresinEpoxideRoute(Component):
    source = (
        "Reactome R-HSA-9024983 and R-HSA-9020274. Freedman et al. 2020 "
        "Biochemistry 59:1832 (PMID 32324389, PMC7729281), purified human "
        "enzymes: measured h12-LOX kcat/KM 14.0 per s per micromolar on "
        "DHA with 81% 14S-HpDHA, and 0.0024 per s per micromolar for "
        "14S-HpDHA to 13S,14S-epoxy-DHA. Measured allosteric Kd 3.5 "
        "micromolar for 14S-HpDHA lowering epoxidation. Deng et al. 2014 "
        "(PMID 25036362) report equal AA and DHA efficiency for "
        "recombinant human 12-LOX and 13R,14S-diHDHA from the epoxide "
        "with soluble epoxide hydrolase. Dalli et al. 2013 (PMID "
        "23504711) show macrophage conversion of the epoxide to MaR1 by "
        "a hydrolase other than LTA4H. "
        "Borrowed: the l11_alox12 scale, 1/(U T) at unit O2 with the "
        "arachidonate Km 12.6 micromolar set to 1 U, reused for DHA. "
        "Epoxidation keeps the measured 0.0024/14.0 ratio on that scale "
        "and the Kd becomes 3.5/12.6 U. Borrowed l06_alox15 GPX1 "
        "coefficient 0.15/(U² T). "
        "Assumed: competent iron-loaded enzyme, DHA and arachidonate "
        "exclude each other and the peroxide from one site, complete "
        "allosteric inhibition at saturation, EPHX2 hydrolase 1/T with a "
        "1 U midpoint, and 1/T opening that lumps the unidentified MaR1 "
        "hydrolase with aqueous hydrolysis to 7,14-diol isomers. The "
        "measured epoxidation used released peroxide. Conversion without "
        "release would be faster, so treat it as a lower bound."
    )
    enzyme: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    minor: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    epoxide: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    diol: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half_site = parameter(1 * U, within=(0.001, 1000))
    main_share = parameter(0.81, nonnegative=True)
    minor_share = parameter(0.19, nonnegative=True)
    # 0.0024 / 14.0 of the oxygenation efficiency activity / half_site at unit O2.
    epoxidation = parameter(0.00017 / (U * T), nonnegative=True)
    half_allosteric = parameter(0.28 * U, within=(0.001, 1000))
    removal = parameter(0.15 / (U * U * T), nonnegative=True)
    hydration = parameter(1 / T, nonnegative=True)
    half_epoxide = parameter(1 * U, within=(0.001, 1000))
    opening = parameter(1 / T, nonnegative=True)
    # The arachidonate law in l11_alox12 carries the matching DHA term, so
    # each acid slows the other at the shared site. Dalli 2013 also report
    # about 60% less arachidonate conversion with the epoxide. Its mechanism
    # is unresolved and is not represented.
    oxygenation = activity * enzyme * gas * acid / (half_site + acid + competitor)
    oxidize = cycle(
        rate=main_share * oxygenation,
        per_cycle=[move(1, acid, peroxide), spend(1, gas)], publish_extent=True,
    )
    oxidize_minor = cycle(
        rate=minor_share * oxygenation,
        per_cycle=[move(1, acid, minor), spend(1, gas)], publish_extent=True,
    )
    dehydrate = cycle(
        rate=epoxidation * enzyme * peroxide * half_site
        / ((half_site + acid + competitor) * (1 + peroxide / half_allosteric)),
        per_cycle=[move(1, peroxide, epoxide)], publish_extent=True,
    )
    reduce = cycle(
        rate=removal * reductase * peroxide * reduced,
        per_cycle=[move(1, peroxide, alcohol), spend(2, reduced), form(1, oxidized)],
        publish_extent=True,
    )
    hydrolyze = cycle(
        rate=hydration * hydrolase * epoxide / (half_epoxide + epoxide),
        per_cycle=[move(1, epoxide, diol)], publish_extent=True,
    )
    open_ring = cycle(
        rate=opening * epoxide,
        per_cycle=[move(1, epoxide, opened)], publish_extent=True,
    )


hpdha = cell.stock(cytosol, "free_14s_hpdha", U)
minor = cell.stock(cytosol, "alox12_minor_hpdha_isomers", U)
hdha = cell.stock(cytosol, "free_14s_hdha", U)
epoxide = cell.stock(cytosol, "epoxy_13s_14s_maresin", U)
maresin2 = cell.stock(cytosol, "maresin_2_13r_14s_dihdha", U)
opened = cell.stock(cytosol, "maresin_1_and_7_14_dihdha_isomers", U)
route = MaresinEpoxideRoute(
    enzyme=alox12, competitor=arachidonate, gas=oxygen, acid=dha, peroxide=hpdha,
    minor=minor, alcohol=hdha, epoxide=epoxide, reductase=gpx1, reduced=gsh,
    oxidized=gssg, hydrolase=ephx2, diol=maresin2, opened=opened,
).named("l10_alox12_maresin_route")
# ALOX12 and EPHX2 supply and loss stay with l11_alox12 and l05_ephx2. The
# epoxide hydrolase and lipid phosphatase of EPHX2 are separate domains, so
# no competition with LPA is added. Policies here are for later co-users.
parts: tuple[Component, ...] = (
    route,
    Access(pool=hpdha).named("l10_14s_hpdha_access"),
    Access(pool=epoxide).named("l10_13s_14s_epoxy_maresin_access"),
)
start: dict[Stock, Quantity] = {
    hpdha: 0 * U, minor: 0 * U, hdha: 0 * U,
    epoxide: 0 * U, maresin2: 0 * U, opened: 0 * U,
}
