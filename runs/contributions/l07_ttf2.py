"""TTF2 can recycle promoter-proximal Pol II before productive entry.

Q9UNY4 RHEA:13065, PMID 9748214 supports human DNA-dependent ATPase
activity. PMC3806456 implicates TTF2 and XRN2 in early termination.
Use a conditional nuclear TTF2 cohort with permissive RNA processing,
excluding chains that have entered productive elongation. No change
to CDK13 labels or transcription of an already completed message.

Compare 0 and 0.5 U enzyme at matched paused Pol II and ATP. Follow
competition with Integrator and P-TEFb release, then precursor output.
Each event returns one free polymerase and counts one early RNA end.
No full-length transcript. ATP debit equals ADP and Pi release.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import accessibility as ac, protein_turnover as pt
from runs import expression_sources
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class EarlyPolRelease(Component):
    source = (
        "PMC3806456. Borrow l06_wdr73 1/T encounter at 1 U enzyme "
        "and ATP. One ATP equivalent per release is illustrative. "
        "Assume rapid nucleotide exchange and buffered water."
    )
    enzyme: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    terminate = cycle(
        rate=activity * enzyme * paused * atp,
        per_cycle=[move(1, paused, free), form(1, ends), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_ttf2", U)
ends = cell.stock(nucleus, "ttf2_early_rna_ends", U)
start: dict[Stock, Quantity] = {active: 0 * U, ends: 0 * U}
release = EarlyPolRelease(
    enzyme=active, paused=ac.paused, free=ac.free, ends=ends, atp=atp_c, adp=adp_c, pi=phosphate_c,
)
parts: tuple[Component, ...] = (
    release,
    pt.synthesis(active, 0 * U / T, source="Optional active TTF2 nuclear import."),
    pt.degradation(active, 0.1 / T, source="Borrow Integrator 10 T mean lifetime."),
)


# TTF2 (UniProt Q9UNY4, RHEA:13065) supplies the nucleus pool read by EarlyPolRelease.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "TTF2", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
