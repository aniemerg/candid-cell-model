"""Human-GEM 2.2.0 MAR05459, MAR05462, MAR05465 and MAR05466. Retain reversible
1:1 exchange but select LAT2/CD98hc from PMC8670485 because
glycine is poorly transported by LAT1. PMID 10391916 LAT2 oocyte
kinetics place tryptophan, leucine and glutamine in the higher affinity group
and glycine in the lower. Use 100 and 250 µM as illustrative group
values at 100 µM/U, borrowing the LAT2 leucine convention.

MAR05088. Choose SLC7A8:CD98 with the obligatory exchange
of PMID 11847106. Use glycine as explicit counter-substrate and
assume glutamine-like binding for its shorter amide analogue
asparagine. At matched ATB0+ input compare NARS1 access and GART
substrate with rising bath asparagine. Each asparagine entering
costs one cytosolic glycine and no sodium via LAT2.

For MAR05465 assume reduced L-cysteine has the same effective scale
as glycine (small LAT2 substrates, Wagner et al. 2001). Keep cystine
separate and omit redox conversion. Vary CTH output and compare
GART access to glycine and cysteine available to CARS1. Cysteine
loss to bath equals glycine gain for this branch.

At matched SNAT1 input vary bath tryptophan and follow QARS1,
WARS1, GART and leucine-limited cargo completion. Every glycine moved exchanges one amino
acid in the opposite direction. No explicit Na coupling. Use the
original fixed surface cohort in a short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_grin1 import glycine as gly_o
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l05_snat1 import glutamine, outside
from runs.contributions.l06_cth import cysteine
from runs.contributions.l06_wars1 import trp
from runs.contributions.l08_atb_histidine import asn_out, asn
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_lat2 import carrier, leucine, outside_leu
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlycineExchange(Component):
    source = (
        "Assume equal volumes, symmetric occupancy and 1/T limit "
        "for glycine exchanges. The original alanine/leucine pair "
        "uses its own dilute approximation."
    )
    active: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    qi: Stock = reads_amount(U)
    qo: Stock = reads_amount(U)
    wi: Stock = reads_amount(U)
    wo: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    lo: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _internal = 1 * U + ni + qi + wi + li + 0.4 * (gi + ci)
    _external = 1 * U + no + qo + wo + lo + 0.4 * (go + co)
    _rate = 0.4 * turnover * active / _internal / _external
    entry_n = cycle(rate=_rate * no * gi, per_cycle=[move(1, no, ni), move(1, gi, go)], publish_extent=True)
    exit_n = cycle(rate=_rate * ni * go, per_cycle=[move(1, ni, no), move(1, go, gi)], publish_extent=True)
    entry_c = cycle(rate=_rate * 0.4 * co * gi, per_cycle=[move(1, co, ci), move(1, gi, go)], publish_extent=True)
    exit_c = cycle(rate=_rate * 0.4 * ci * go, per_cycle=[move(1, ci, co), move(1, go, gi)], publish_extent=True)
    entry_l = cycle(rate=_rate * lo * gi, per_cycle=[move(1, lo, li), move(1, gi, go)], publish_extent=True)
    exit_l = cycle(rate=_rate * li * go, per_cycle=[move(1, li, lo), move(1, go, gi)], publish_extent=True)
    entry_q = cycle(rate=_rate * qo * gi, per_cycle=[move(1, qo, qi), move(1, gi, go)], publish_extent=True)
    exit_q = cycle(rate=_rate * qi * go, per_cycle=[move(1, qi, qo), move(1, go, gi)], publish_extent=True)
    entry_w = cycle(rate=_rate * wo * gi, per_cycle=[move(1, wo, wi), move(1, gi, go)], publish_extent=True)
    exit_w = cycle(rate=_rate * wi * go, per_cycle=[move(1, wi, wo), move(1, go, gi)], publish_extent=True)


cys_o = cell.stock(cytosol, "cysteine_outside", U)
trp_o = cell.stock(cytosol, "tryptophan_outside", U)
route = GlycineExchange(active=carrier, gi=glycine, go=gly_o, qi=glutamine, qo=outside,
                        wi=trp, wo=trp_o, li=leucine, lo=outside_leu, ci=cysteine, co=cys_o,
                        ni=asn, no=asn_out)
parts: tuple[Component, ...] = (route, Access(pool=asn_out).named("external_asparagine_access"))
start: dict[Stock, Quantity] = {trp_o: 0 * U, cys_o: 0 * U}
