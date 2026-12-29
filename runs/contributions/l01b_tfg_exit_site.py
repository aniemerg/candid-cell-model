"""Q92734 TFG. Organized exit sites are what put COPII cargo-binding
slots into service, so TFG decides how much of the shared coat capacity
every secretory route in this cell can actually use.

Where the cargo enters and leaves. It does not enter here: this file
adds no cargo. It changes the pool through which all of it passes.
l11_copii owns copii_available_capacity, a reusable cargo-binding slot
that Budding spends and uncoating returns, and the per-cargo Budding
instances elsewhere in this cell bud against that same pool: the surface
cohort here, CDHR2 in l12_cdhr2, CDHR5 in l02_ush1c, WNT1 in
l01_wnt1_export, the ITGA10:ITGB1 receptor in l01_itga10_export and the
others. Its single allocation ceiling is declared there. What this file
adds is where those slots come from.

What that capacity absorbs, plainly. One unit of copii_available_capacity
is one cargo-binding slot at an exit site. It lumps the SEC23/SEC24,
SEC13/SEC31 and SAR1 material that forms a coat, SAR1's GTP cycle, and
the number of slots an exit site presents; no subunit of it is resolved,
and nothing in this cell counts coat proteins. The latent pool added
here is that same material not organized into a site: unknown in amount,
not zero, and supplied as an input. Anything the live pool gains is
shared with every other secretory route at once, which is the point of
the mechanism and also its main caution.

The step. PMID 21478858 (Witte et al. 2011, Nature Cell Biology; the
record's IDA for GO:0070971, endoplasmic reticulum exit site, and its
IMP for GO:0006888, ER to Golgi vesicle-mediated transport) places TFG
at ER exit sites and reports that losing it impairs ER-to-Golgi
transport. So mobile TFG is read here as licensing a site: one TFG
equivalent taken into an organized site brings one latent slot into
service, and a site that dissolves gives the TFG back and takes one slot
out of service again. That reverse direction is the depletion result,
and it is why the loss of TFG reaches cargo that never touches TFG.

Not asserted. TFG self-associates into higher-order oligomers and
interacts with SEC16 and the ERGIC side of the interface; neither the
oligomer size nor the SEC16 contact is written, so one site equivalent
stands for however many TFG molecules an exit site holds, in the way
l02_polarity counts functional partner sets rather than molecules.
Nothing is claimed about carrier size, ERGIC clustering, the associated
microtubules of the function lead, or secretion rate beyond the slot
count. Implemented here, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import free as live
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ExitSiteLicensing(Component):
    source = (
        "Measured: the localization and the depletion phenotype of "
        "PMID 21478858, direction only. No occupancy, exchange rate or "
        "slot count per site is reported there, and the live-cell SEC24 "
        "exchange half-time of about 4 s that l11_copii already cites has "
        "no mapping to T, so neither rate here is measured. Borrowed: "
        "1/(U T) association at unit partners and a 4 T residence, the "
        "scales this cell uses for reversible scaffold occupancy. "
        "Assumed: one slot per organized site, no cooperativity between "
        "sites, TFG held and returned intact, and capacity conserved "
        "between the latent and live pools rather than made or destroyed. "
        "The release cycle draws on the live pool, so taking a slot out of "
        "service competes with budding for it under the ceiling l11_copii "
        "declares; with no sites formed neither cycle runs and the "
        "reference cell's 1 U of live capacity is untouched."
    )
    mobile: Stock = reads_amount(U)
    latent: Stock = reads_amount(U)
    live: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    license = cycle(rate=on * mobile * latent,
                    per_cycle=[move(1, mobile, site), move(1, latent, live)],
                    publish_extent=True)
    dissolve = cycle(rate=off * site,
                     per_cycle=[move(1, site, mobile), move(1, live, latent)],
                     publish_extent=True)


# Measured: non-dividing primary human hepatocyte half-lives (Mathieson
# et al., PMID 29449567, Data 2 row 4842): TFG 107.519 h and 111.857 h.
# Mean on this cell's 10 min per T clock, the mapping l03_gfm2 and
# l12_cdhr2 use. A whole-protein hepatocyte rate, applied once, to the
# mobile pool: TFG held in a site is protected, and an organized site is
# longer lived than a free chain here. Replaceable.
mobile = cell.stock(cytosol, "mobile_tfg", U)
latent = cell.stock(cytosol, "copii_latent_capacity", U)
site = cell.stock(cytosol, "tfg_organized_exit_site", U)
parts: tuple[Component, ...] = (
    ExitSiteLicensing(mobile=mobile, latent=latent, live=live,
                      site=site).named("l01b_tfg_exit_site_licensing"),
    # Mobile TFG is drawn by licensing and by its own loss, so it carries
    # a policy. The latent pool has one draw and needs none, and the live
    # pool keeps the single ceiling l11_copii declares for it.
    Access(pool=mobile).named("l01b_mobile_tfg_access"),
    synthesis(mobile, 0 * U / T,
              source="Optional TFG input, off by default. No Translation makes it yet and "
                     "the hepatocyte abundance table gives TFG no copy number: the amount "
                     "is unknown, not zero."),
    degradation(mobile, 0.693147 / (109.688 * 6 * T),
                source="PMID 29449567 Data 2 row 4842, TFG 107.519 and 111.857 h in "
                       "non-dividing primary human hepatocytes, mean at 10 min per T; "
                       "see the note above. The only loss of TFG."),
)
# Compare budding of every cargo in the cell, the loaded and outbound
# states, and surface arrival, at a matched latent capacity across TFG
# inputs, then with TFG withheld so formed sites dissolve and slots
# return to latency. Each site holds one TFG and accounts for one slot.
start: dict[Stock, Quantity] = {mobile: 0 * U, latent: 0 * U, site: 0 * U}
