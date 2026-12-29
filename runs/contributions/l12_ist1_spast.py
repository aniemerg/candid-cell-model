"""R-HSA-9668405, PMID 26040712. Resolve a late-anaphase cohort
with explicit IST1 and CC2D1B at LEM2:CHMP7:ESCRT-III rings. Use
l09_chmp7 EnvelopeClosure.severing=0 for this comparison so implicit
IST1 does not bypass the resolved step. With no loose CC2D1B the
original approximation remains available. Assume unmodified, free
l09_ulk3 IST1 is exchangeable between late mitotic sites.

At fixed openings compare free spastin for other junctions and
VPS4A occupancy across IST1 inputs. Both intermediates contain
one opening, junction, CHMP7, patch, IST1 and CC2D1B equivalent.
Only loaded holds a spastin hexamer. The cut feeds existing closure.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_chmp7 import occupied, cleared, active, ends, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ulk3 import plain
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpindleRecruitment(Component):
    source = (
        "Assume joint IST1 and CC2D1B arrival, one motor hexamer "
        "per competent patch, 1 T unit encounters and 2 T motor "
        "residence before escape. Match l09_chmp7 unit ATP timing "
        "and effective cost, releasing accessories before VPS4A."
    )
    patch: Stock = reads_amount(U)
    ist: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    cut_site: Stock = reads_amount(U)
    termini: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    organize = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    prepare = cycle(rate=organize * patch * ist * partner,
                    per_cycle=[move(1, patch, ready), spend(1, ist), spend(1, partner)])
    recruit = cycle(rate=capture * ready * motor,
                    per_cycle=[move(1, ready, loaded), spend(1, motor)])
    abort = cycle(rate=release * loaded,
                  per_cycle=[move(1, loaded, ready), form(1, motor)])
    sever = cycle(rate=activity * loaded * atp, publish_extent=True,
                  per_cycle=[move(1, loaded, cut_site), form(2, termini), form(1, motor),
                             form(1, ist), form(1, partner), move(1, atp, adp), form(1, pi)])


partner, ready, loaded = stocks = tuple(
    cell.stock(cytosol, name, U) for name in
    ("available_cc2d1b", "lem2_escrt_ist1_cc2d1b", "lem2_escrt_ist1_cc2d1b_spast")
)
parts: tuple[Component, ...] = (
    Access(pool=active).named("spastin_hexamer_access"),
    Access(pool=occupied).named("spindle_ring_access"),
    Access(pool=loaded).named("ist1_spast_access"),
    SpindleRecruitment(patch=occupied, ist=plain, partner=partner, ready=ready, motor=active,
                       loaded=loaded, cut_site=cleared, termini=ends, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
