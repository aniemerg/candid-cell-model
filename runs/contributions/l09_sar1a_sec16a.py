"""UPF-Q9NR31-O15027. SAR1-GTP keeps SEC16A on ER exit sites.

PMID 17005010 (Watson et al. 2006, human cells, text read at
PMC1761133): GDP-restricted Sar1-T39N causes near complete loss of
endogenous Sec16 puncta, GTP-restricted Sar1-H79G leaves Sec16 on
exit sites, and the authors suggest that Sar1-GTP prevents Sec16
dissociation. The construct's SAR1 paralog is not used to tell
SAR1A from SAR1B, so both GTP-loaded pools count here.

Before this, exit-site SEC16A arrived through l11_erk_sec16a and
never left. Now it returns to the mobile pool unless GTP-loaded
SAR1 holds it, and SAR1-GTP also helps mobile SEC16A dock. Compare
er_sar1a_gtp at fixed SEC16A and follow SEC13 binding and the ER
cargo capacity in l08_sec16b. Count SEC16A as mobile, ERK-marked,
exit-site or SEC13-bound. SAR1-GTP is read, not used up. SAR1A,
SAR1B and SEC16A all start at zero, so the default cell is unchanged.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_sec16b import sec16a
from runs.contributions.l11_erk_sec16a import mobile
from runs.contributions.l11_sar1a import active as sar1a
from runs.contributions.l11_sar1b import active as sar1b


class SarRetention(Component):
    source = (
        "PMID 17005010 is qualitative, with no rate, affinity or "
        "stoichiometry. Assume 1/(U T) docking at unit SAR1-GTP and "
        "1/T departure, the SEC16B scales of l08_sec16b. Assume "
        "departure is halved at 0.5 U SAR1-GTP. SEC13-bound SEC16A "
        "is protected until SEC13 leaves. SEC16 self-assembly, which "
        "overcame Sar1-T39N when Sec16 was overexpressed, is left out."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    departure = parameter(1 / T, nonnegative=True)
    half = parameter(0.5 * U, nonnegative=True)
    dock = cycle(rate=docking * (first + second) * free,
                 per_cycle=[move(1, free, localized)], publish_extent=True)
    leave = cycle(rate=departure * localized * half / (half + first + second),
                  per_cycle=[move(1, localized, free)], publish_extent=True)


parts: tuple[Component, ...] = (
    SarRetention(first=sar1a, second=sar1b, free=mobile,
                 localized=sec16a).named("l09_sar1_sec16a_retention"),
)
start: dict[Stock, Quantity] = {}
