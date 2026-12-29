"""With a matrix palmitoyl-DHAP pulse, vary cytosolic AGPS precursor.
Compare ACAA1 delivery and DHRS7B ester reduction. Count one PEX7 in
loaded, competent and docked, one PEX5L in the last two. Delivery
leaves both at the occupied site for the common recovery pathway.
Count one backbone in each substrate and ether or ester product, one
palmitoyl group released per ether and one alcohol chain retained.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l08_pts2 import ThiolaseImport, pex7, pex5l, available, occupied
from runs.contributions.l10_dhrs7b import ketone
from runs.contributions.l06_c24_to_c14 import acids
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class SynthaseImport(ThiolaseImport):
    source = (
        "R-HSA-9033514 O00116. Use ACAA1 PTS2 handoff order, unit "
        "encounters and 1 T release. Deliver one imported pro-AGPS "
        "for TYSND1 processing per R-HSA-9033506. Assume rapid FAD "
        "loading by completion of maturation. PMID 35579278 EV2 Tab3 row 1972 hepatocyte AGPS "
        "520000 copies/cell does not fix active matrix U."
    )


class EtherBranch(Component):
    source = (
        "PMID 10692424 acyl exchange without net redox. Choose C16:0 "
        "on both substrates, retain bound FAD, buffer protons and "
        "follow forward flux only. Assume a competing outward transfer "
        "to the DHRS7B-accessible face without specifying a transporter. "
        "Borrow DHRS7B dilute unit activity and 1 T transfer. Allocate "
        "two pools/T to paired routes and PTS2 receptor captures."
    )
    receptor: Stock = reads_amount(U)
    coreceptor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    ether: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    short_access = share(receptor, capacity=limit * receptor, grant=proportional)
    long_access = share(coreceptor, capacity=limit * coreceptor, grant=proportional)
    choice = share(ester, capacity=limit * ester, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    exchange = cycle(rate=activity * enzyme * ester * alcohol,
                     per_cycle=[move(1, ester, ether), spend(1, alcohol), form(1, acid)],
                     publish_extent=True)
    expose = flow(source=ester, target=outer, rate=transfer * ester, publish_total=True)


precursor, loaded, competent, docked = (
    cell.stock(cytosol, name, U) for name in (
        "agps_precursor", "pex7_agps", "pex5l_pex7_agps", "agps_pex5l_pex7_on_site",
    )
)
imported = cell.stock(peroxisome, "imported_pro_agps", U)
acid = acids[16]
active, ester, alcohol, ether = (
    cell.stock(peroxisome, name, U) for name in (
        "active_agps", "palmitoyl_dhap", "hexadecanol", "hexadecyl_dhap",
    )
)
parts: tuple[Component, ...] = (
    SynthaseImport(precursor=precursor, receptor=pex7, loaded=loaded, long=pex5l,
                   competent=competent, docked=docked, vacant=available, occupied=occupied, mature=imported),
    EtherBranch(receptor=pex7, coreceptor=pex5l, enzyme=active, ester=ester, outer=ketone,
                alcohol=alcohol, ether=ether, acid=acid),
    # One policy for hexadecanol, spent by the ether exchange here and by
    # the wax ester AWAT2 makes from it (l06_awat2_wax).
    Access(pool=alcohol).named("hexadecanol_access"),
    synthesis(precursor, 0 * U / T, source="Optional cytosolic AGPS precursor pulse."),
    # Retirement of active AGPS moved to l06b_agps_gnpat_stability, which
    # owns it alone. The flat 0.05/T borrowed from the ACAA1 20 T active
    # lifetime absorbed the GNPAT dependence the RCDP complementation
    # groups show (PMID 10215861, PMID 10415121); it is now the protected
    # limit of a partner-dependent loss. The hepatocyte half-lives of
    # 70.346 and 67.626 h (PMID 29449567 Data 2 row 138) still lack a T
    # mapping and are not converted there either.
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (precursor, loaded, competent, docked, imported, active, ester, alcohol, ether)
}
