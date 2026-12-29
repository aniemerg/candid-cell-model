"""FAM20B can divert a Golgi linker into phosphate-dependent processing.

O75063 RHEA:19461, PMIDs 19473117 and 24425863. Isolate the
Gal-Gal-Xyl stage. Include direct GlcAT-I consumption of unmodified
precursor as in l12_b3gat3. PXYLP1 may return an uncompleted site
for another attempt, each phosphorylation spending fresh luminal ATP.
No inference about net GAG abundance or earlier phosphorylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_pxylp1 import phosphorylated
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l11_fam20c import adp, atp
from runs.contributions.l12_b3gat3 import precursor
from runs.protein_turnover import degradation, synthesis


class LinkerKinase(Component):
    source = (
        "Borrow FAM20C illustrative 1 U ATP half-point and 1/T hazard "
        "at unit stocks. Assume dilute trisaccharide, buffered metal and "
        "protons. Proportionally share up to two unit demands per T."
    )
    active: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(2 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    site_access = share(site, capacity=limit * site, grant=proportional)
    nucleotide_access = share(atp, capacity=limit * atp, grant=proportional)
    mark = cycle(rate=activity * active * site * atp / (half + atp),
                 per_cycle=[move(1, site, marked), move(1, atp, adp)], publish_extent=True)


active = golgi_stock("active_fam20b")
route = LinkerKinase(active=active, site=precursor, marked=phosphorylated, atp=atp, adp=adp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume steady luminal kinase delivery at 1 U."),
    degradation(active, 0.05 / T, source="Match FAM20C illustrative 20 T residence."),
)
# At fixed Golgi ATP and uronate compare PXYLP1 completion and direct
# GlcAT-I transfer across FAM20B activity. Phosphorylation extent equals
# change in marked sites plus both PXYLP1 extents. No new linker input.
start: dict[Stock, Quantity] = {active: 1 * U}
