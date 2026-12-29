"""GP-Q9UK41-0045732. ESCRT-I with VPS28 carries EGF and its receptor inward.

PMID 11916981 (Bishop et al. 2002, HeLa and A431 cells, read at
PMC2173266): TSG101 and VPS28 bind ubiquitin on endosomes holding
internalized EGF receptor. After injection of anti-VPS28 the EGF signal
left at 3 h was 467 +/- 31% of that in control-injected cells, while
transferrin recycling was normal. TSG101 depletion also traps EGF.
PMID 16371348 (2006, abstract read): EGF is degraded without ESCRT-II.

l12_trak1 sent Hrs-bound, ubiquitinated EGFR straight to the lysosome
lumen. Hrs now leaves the receptor on the endosome, and the free
UBAP1-VPS28-VPS37A-TSG101 complex of l11_ubap1 captures it and carries
it to the same luminal pool, where terminal peptidases digest it and
SLC38A9 exports the tracer leucine. The held state is the one that
l09_gga3 fills through GGA3. That module needs ESCRT-II to empty it, and
an exit without ESCRT-II is added here. The complex is shared with the
VPS26B cargo of l11_ubap1, and TSG101 with MGRN1, so other cargo slows
EGF loss.

Give one EGFR pulse and vary VPS28 through l09_vps28. Compare receptor
held on endosomes, luminal arrival and leucine. Each tagged chain
carries one EGF as counted in l09_egf, so luminal arrival also counts
EGF. Count EGFR as Hrs-sorted or ESCRT-I-held beside the l12_trak1
and l09_gga3 states, and the complex as free or on cargo. EGFR sorting
cargo starts at zero, so the default cell is unchanged. Implemented,
not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_gga3 import sorted_cargo as held
from runs.contributions.l11_ubap1 import free as escrt_i
from runs.contributions.l12_trak1 import late, sorted_cargo


class EscrtOneSorting(Component):
    source = (
        "PMID 11916981 for the requirement, no rate. Borrow the 1/(U T) "
        "capture and 0.25/T release of l11_ubap1 and assume 1/T inward "
        "budding with ESCRT-III and VPS4 lumped. The 0.1/T background "
        "stands for resident ESCRT-I outside the explicit pulse, as "
        "l11_vps25 does. The 467% signal is a check on a VPS28-poor run, "
        "not an input. The ubiquitin package stays with the receptor."
    )
    cargo: Stock = reads_amount(U)
    escrt: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    budding = parameter(1 / T, nonnegative=True)
    resident = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=capture * escrt * cargo, per_cycle=[move(1, cargo, held), spend(1, escrt)])
    escape = cycle(rate=release * held, per_cycle=[move(1, held, cargo), form(1, escrt)])
    deliver = cycle(rate=budding * held,
                    per_cycle=[move(1, held, lumen), form(1, escrt)], publish_extent=True)
    background = flow(source=cargo, target=lumen, rate=resident * cargo, publish_total=True)


parts: tuple[Component, ...] = (
    EscrtOneSorting(cargo=sorted_cargo, escrt=escrt_i, held=held,
                    lumen=late).named("l09_escrt_i_egfr_sorting"),
)
start: dict[Stock, Quantity] = {}
