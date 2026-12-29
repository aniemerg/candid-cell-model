"""R-HSA-446364 PMID 16531412 identifies a single migfilin
binding site for VASP EVH1 and complexes in suspended and adherent
cells. Count accessible EVH1 sites on assembled VASP, not tetramers.
Assume ordered exchange via free sites, delaying filamin capture
while VASP is retained without inferring shared binding residues.
Use equal encounter and 1 T dwell as in migfilin recruitment. Keep
the existing allocation on recruited migfilin. Vary available VASP
at equal kindlin occupancy and compare ACTB tethering. Hepatocyte
FBLIM1 total does not set free adhesion-site abundance."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l01_migfilin import migfilin, recruited
from runs.contributions.l09_turnover import Access


class MigfilinSites(Component):
    source = __doc__
    sites: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * free * sites,
                 per_cycle=[move(1, free, mobile), spend(1, sites)])
    release = cycle(rate=off * mobile,
                    per_cycle=[move(1, mobile, free), form(1, sites)])
    localize = cycle(rate=capture * recruited * sites,
                     per_cycle=[move(1, recruited, local), spend(1, sites)], publish_extent=True)
    return_site = cycle(rate=off * local,
                        per_cycle=[move(1, local, recruited), form(1, sites)])


sites = cell.stock(cytosol, "accessible_vasp_evh1", U)
mobile = cell.stock(cytosol, "migfilin_vasp", U)
local = cell.stock(cytosol, "beta1_kindlin2_migfilin_vasp", U)
reaction = MigfilinSites(
    sites=sites,
    mobile=mobile,
    local=local,
    free=migfilin,
    recruited=recruited,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=migfilin).named("free_migfilin_access"),
    Access(pool=sites).named("vasp_evh1_access"),
)
start: dict[Stock, Quantity] = {
    sites: 0 * U,
    mobile: 0 * U,
    local: 0 * U,
}
