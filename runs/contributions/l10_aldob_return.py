"""Complete the reverse fructolysis leg of l10_aldob in the hepatic
cohort. Compare DHAP diversion from TPI1 and GPD1 with and without
free glyceraldehyde at fixed FBP. GCKR can read the recovered F1P.
One C3 phosphate and one unphosphorylated C3 return one C6 phosphate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_aldob import active, glyceraldehyde, f1p, tag1p
from runs.contributions.l10_fbp2 import fbp, dhap


class FructoseCondensation(Component):
    source = (
        "P05062 PMID 10970798, Human-GEM MAR04356 reversible F1P balance. "
        "Use dilute triose binding and mirror the original ALDOB hexose "
        "competition with both Km at 1 U. Assume 1 U DHAP*glyceraldehyde/F1P "
        "at balance in model units, fixing reverse scale from forward 1/T. "
        "Same active cohort and lifetime. Hepatocyte total protein half-lives "
        "284 and 402 h (PMID 29449567) do not calibrate active loss in T."
    )
    enzyme: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    epimer: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    condense = cycle(
        rate=activity * enzyme * ketone * aldehyde / (1 + (mono + bis + epimer / 5) / (1 * U)),
        per_cycle=[spend(1, ketone), spend(1, aldehyde), form(1, mono)], publish_extent=True,
    )


reverse = FructoseCondensation(
    enzyme=active, ketone=dhap, aldehyde=glyceraldehyde, mono=f1p, bis=fbp, epimer=tag1p,
)
parts: tuple[Component, ...] = (reverse,)
start: dict[Stock, Quantity] = {}
