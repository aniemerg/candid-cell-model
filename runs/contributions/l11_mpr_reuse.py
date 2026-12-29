"""Use the receptor returned by RHOBTB3-dependent MPR stripping.

With a CI-MPR carrier pulse, compare uncovered hydrolase sorting after
TGN fusion versus arrest at the stripped state. Keep returned receptors
in the Rab9 cohort. They are reusable capacity, not hydrolase cargo.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions.l09_nagpa import covered, exposed, sorting
from runs.contributions.l11_rhobtb3 import returned


class ReceptorReuse(Component):
    source = (
        "O94955 PMID 19490898 apparent Km 48 micromolar refers to ATP "
        "during Rab9-regulated ATPase activity, not receptor recognition. "
        "Keep l11_rhobtb3 dilute ATP approximation upstream. PMID 9590177 "
        "MPR recycling and PMC2906551 phosphodiester recognition. Assume "
        "one CI-MPR site per returned vesicle unit and competition between "
        "hydrolases at those extra sites. Borrow NAGPA 1/4 relative "
        "diester efficiency as affinity weighting and 1/T unit throughput. "
        "Assume half occupancy at 1 U exposed client. Resident and AP5 "
        "capacity remain in the baseline."
    )
    receptor: Stock = reads_amount(U)
    masked: Stock = reads_amount(U)
    open_site: Stock = reads_amount(U)
    slow: Flow = reads_flow(U / T)
    fast: Flow = reads_flow(U / T)
    turnover = parameter(1 / T, nonnegative=True)
    _weak = sorting.residual * masked
    _rate = turnover * receptor / (open_site + _weak + 1 * U)
    enhance_covered = control(target=slow, replace=slow.baseline + _rate * _weak)
    enhance_exposed = control(target=fast, replace=fast.baseline + _rate * open_site)


reuse = ReceptorReuse(receptor=returned, masked=covered, open_site=exposed,
                      slow=sorting.bypass, fast=sorting.route)
parts: tuple[Component, ...] = (reuse,)
start: dict[Stock, Quantity] = {}
