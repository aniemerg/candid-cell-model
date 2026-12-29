"""R-HSA-9838321 PMID 23201127. Human TFAM HMG1 phosphorylation
impairs DNA association. Follow a finite matrix TFAM pulse with
one effective inhibitory phosphate. Assume complete exclusion of
marked TFAM from the protected DNA-bound state. Both unbound forms
remain LONP1 substrates. No DNA synthesis or sequence dependence.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_lonp1 import LonCapture, lon, atp_m, adp_m, phosphate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Packaging(Component):
    source = (
        "Assume one TFAM per available binding unit, 1 T capture "
        "at unit inputs and 5 T residence. Use active matrix PRKACA "
        "as a conditional pulse, 1 U ATP midpoint and one transfer "
        "per T at unit proteins and saturating ATP."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * free * site,
                 per_cycle=[move(1, free, protected), spend(1, site)])
    leave = cycle(rate=release * protected,
                  per_cycle=[move(1, protected, free), form(1, site)])
    mark = cycle(rate=transfer * kinase * free * atp / (1 * U + atp),
                 per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)


kinase, free, site, protected, marked = (
    cell.stock(matrix, name, U) for name in (
        "active_matrix_prkaca", "free_tfam", "available_tfam_sites", "dna_bound_tfam", "phospho_tfam",
    )
)
route = Packaging(kinase=kinase, free=free, site=site, protected=protected,
                  marked=marked, atp=atp_m, adp=adp_m)
# Borrow P5CS capture and minimum ATP cost for each unprotected
# form. Retain protein phosphate on retired fragments.
held, tagged, retired, fragments = (
    cell.stock(matrix, name, U) for name in (
        "lon_tfam", "lon_phospho_tfam", "retired_tfam", "retired_phospho_tfam",
    )
)
parts: tuple[Component, ...] = (
    route, Access(pool=free).named("free_tfam_access"),
    degradation(kinase, 0.1 / T, source="Assume 10 T matrix activity lifetime."),
    *(LonCapture(protease=lon, client=c, held=h, retired=r, atp=atp_m, adp=adp_m,
                 pi=phosphate).named(n) for c, h, r, n in (
        (free, held, retired, "lon_tfam_capture"), (marked, tagged, fragments, "lon_ptfam_capture"),
    )),
    Access(pool=held).named("held_tfam_access"), Access(pool=tagged).named("held_ptfam_access"),
)
# At equal TFAM and DNA vary kinase. Compare P5CS retirement.
# Marking extent equals free, Lon-bound and retired phospho-TFAM.
start: dict[Stock, Quantity] = {
    x: 0 * U for x in (kinase, free, site, protected, marked, held, tagged, retired, fragments)
}
