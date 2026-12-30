"""Late pit recruitment shares SNX9 and N-WASP with PI(4,5)P2 sites.

Follow surface PI4P, PI(3,4)P2 and both new bound states. Compare
ARP2/3 recruitment with and without the localized kinase at fixed
adaptor, ATP and filament. INPP5K can independently supply PI(3,4)P2.
For recruitment seed mobile kinase and competent pits only. Count
enzyme once in kinase, EPN3, clathrin, AP2 and PI(4,5)P2 totals.
Compare AAK1 access to those same pits. An enzyme pulse represents
preoccupied pits, each returning a competent site upon release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import destinations, l01_arp
from runs.contributions.l01_snx9 import PitRecruitment, PitBranchRecruitment, snx9, wasl
from runs.contributions.l05_orp6 import pm_pi4p
from runs.contributions.l09_epsin_egfr import competent
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_inpp5k import pair
from runs.contributions.l11_pik3c2b import EndosomePiThreeKinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ClathrinRecruitment(Component):
    source = (
        "R-HSA-8868071 PMID 10766823 coated vesicles and PMID 11239472 "
        "clathrin activation. Select one mobile kinase per clathrin "
        "site in an EPN3-AP2 pit. Assume activity only during residence "
        "and exclude simultaneous cargo selection. Match 1 T recruitment "
        "at unit inputs and 2 T residence of EPN3. Protect bound kinase. "
        "PMID 35579278 EV2 Table 3 row 2027 estimates 33000 copies "
        "per hepatocyte. PMID 29449567 Data 2 row 3426 half-lives "
        "27.632 and 25.718 h. Ploidy, available fraction, copies/U "
        "and hours/T unresolved. Share mobile supply above 2 pools/T."
    )
    free: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    complex: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=binding * free * site,
                    per_cycle=[move(1, site, complex), spend(1, free)], publish_extent=True)
    leave = cycle(rate=release * complex, per_cycle=[move(1, complex, site), form(1, free)])


class PitKinase(EndosomePiThreeKinase):
    source = (
        "O00443 RHEA:18373, doi:10.1038/nature12360 PI3KC2alpha at "
        "late clathrin pits. Borrow beta isoform ATP midpoint 0.12 U "
        "and 1/T maximal turnover at unit surface PI4P. Mg buffered."
    )


class LatePit(PitRecruitment):
    source = (
        "doi:10.1038/nature12360 PI(3,4)P2-dependent SNX9 enrichment. "
        "Assume access to the shared surface lipid, one lipid per SNX9 "
        "and the same binding and N-WASP rates as PI(4,5)P2 sites."
    )



class PitAccess(Component):
    source = "Borrow 2/T limit from the PI(4,5)P2 pit pathway."
    adaptor: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    adaptor_access = share(adaptor, capacity=ceiling * adaptor, grant=proportional)
    regulator_access = share(regulator, capacity=ceiling * regulator, grant=proportional)


mobile = cell.stock(cytosol, "mobile_pik3c2a", U)
enzyme, docked, active = (
    cell.stock(cytosol, name, U) for name in
    ("pit_active_pik3c2a", "pi34p2_snx9", "pi34p2_snx9_wasl")
)
parts: tuple[Component, ...] = (
    ClathrinRecruitment(free=mobile, site=competent, complex=enzyme),
    PitKinase(enzyme=enzyme, substrate=pm_pi4p, product=pair, atp=atp_c, adp=adp_c),
    synthesis(mobile, 0 * U / T, source="Optional mobile kinase pulse."),
    degradation(mobile, 0.05 / T, source="Borrow PI3KC2beta 20 T mean free lifetime."),
    PitAccess(adaptor=snx9, regulator=wasl),
    LatePit(adaptor=snx9, lipid=pair, docked=docked, regulator=wasl, active=active),
    PitBranchRecruitment(exposed=active, filament=destinations.filament,
                         free=l01_arp.free, bound=l01_arp.bound).named("pi34p2_branch_recruitment"),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, enzyme: 0 * U, docked: 0 * U, active: 0 * U}

parts = (*parts, *shared_draws(enzyme))
