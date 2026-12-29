"""O43264 ZW10, Q9H900 ZWILCH and P50748 ROD (KNTC1). Assemble the
mitotic RZZ unit from its three chains and dock it on a bare
MIS12:NDC80 site, which makes the RZZ-bearing site that Spindly reads
in l01_spdl1. That site was an input before. Either ZW10 or ZWILCH
can now limit it, and through it Spindly priming and dynactin loading.

PMID 12686595 (Williams 2003, Mol Biol Cell 14:1379, fly and human
cells): ZWILCH copurifies with ZW10 and ROD, and the three depend on
one another to reach the kinetochore, so only the full unit docks
here. PMID 20462495 (Civril 2010, Structure 18:616, recombinant
human subunits): ZW10 binds ROD or NAG (NBAS) but not both, RZZ holds
ZWILCH and NRZ holds RINT1. The ZW10 taken here is the free pool of
l04_zw10, so RZZ and the ER tether of l11_nrz compete for it. That
pool is named for interphase but stands for free ZW10 chains.

Direct binding against shared membership: ZWILCH is placed on ROD and
ZW10 joins ROD, following the paper's topology. No direct ZW10 to
ZWILCH contact is assumed. They are in one complex through ROD. The
order, ZWILCH first, is an assumption. One ROD, one ZWILCH and one
ZW10 per tracked unit, half of the 2:2:2 particle, to match the one
effective RZZ site per module of l01_spdl1.

ZWINT (O95229): PMID 15485811 (Wang 2004, J Biol Chem 279:54590,
HeLa cells) and PMID 15824131 (Kops 2005, J Cell Biol 169:49, human
cells) show that ZW10 reaches the kinetochore through Zwint-1 and is
lost from it when Zwint-1 is depleted or the contact is removed, and
PMID 16732327 (Lin 2006, Oncogene 25:6901) maps the ZW10 contact to
the Zwint-1 carboxy terminus. Docking is therefore read against the
ZWINT-bearing KNL1 complex of l01_knl and l12_knl1 and stops without
it. The complex is read and not consumed: l01_knl takes one KNL1
complex per module at its own KMN step, and taking another here would
count it twice. The order of arrival in l01_knl is left as it is.

Optional mitotic cohort, empty by default. No chain turnover within
the pulse, as in l01_ska2. Hepatocyte ZW10 copies and half-lives in
the entry are not used: they do not give a mitotic free fraction.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_knl import knl, sites
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l01_spdl1 import empty
from runs.contributions.l04_zw10 import zw10
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ZwilchOnRod(SkaPairing):
    source = (
        "PMID 20462495 topology, no affinity taken. Assumed 1/(U T) "
        "encounter and 2 T residence, the l01_ska2 scale, so the two "
        "assembly steps differ only in which chain is scarce."
    )


class Zw10OnRod(SkaPairing):
    source = (
        "PMID 20462495: ZW10 binds ROD, exclusive of NAG. The same "
        "assumed 1/(U T) encounter and 2 T residence as the RINT1 "
        "capture in l04_zw10, so neither route is favored by an "
        "invented affinity."
    )


class KinetochoreDocking(Component):
    source = (
        "PMID 12686595 interdependence: only a unit holding all "
        "three chains docks. PMID 15485811 and 15824131: ZW10 "
        "needs Zwint-1 at the kinetochore, direction only, no "
        "rate. Assumed: docking saturates in the ZWINT-bearing "
        "KNL1 complex with a synthetic 1 U half scale, and capture "
        "is 2/(U T) so that at the default 1 U of that complex it "
        "equals the 1/(U T) used elsewhere in l01_knl. No release "
        "within the pulse, matching the stable assemblies there. "
        "The BUB1 contribution to docking is not resolved."
    )
    unit: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    dock = cycle(rate=capture * unit * bare * adaptor / (half + adaptor),
                 per_cycle=[spend(1, unit), move(1, bare, loaded)], publish_extent=True)


# Owned here: free ROD, free ZWILCH, their pair and the soluble unit.
# Free ZW10 (l04_zw10), bare sites and the KNL1 complex (l01_knl) and
# RZZ-bearing sites (l01_spdl1) keep their owners. The two shared pools gained a second
# user here, so their one policy was added in the owner's file.
rod, zwilch, pair, unit = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "mitotic_free_kntc1", "mitotic_free_zwilch", "kntc1_zwilch", "soluble_rzz",
    )
)
parts: tuple[Component, ...] = (
    ZwilchOnRod(first=rod, second=zwilch, pair=pair).named("l01_rzz_zwilch_on_rod"),
    Zw10OnRod(first=pair, second=zw10, pair=unit).named("l01_rzz_zw10_on_rod"),
    KinetochoreDocking(unit=unit, bare=sites, adaptor=knl,
                       loaded=empty).named("l01_rzz_kinetochore_docking"),
    Access(pool=pair).named("l01_kntc1_zwilch_access"),
    Access(pool=unit).named("l01_soluble_rzz_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
