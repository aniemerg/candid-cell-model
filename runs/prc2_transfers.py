"""Resolve both PRC2 writers into three distributive transfers in the expanded cell.

Use shared_cell.donor_limited() for this alternative. It substitutes both
writers in the same inventory. The original SC01 and the standard pooled
scenario keep their two-state comparison and their original counters.

Reactome R-HSA-5638332 supports a SAM-dependent methyl transfer. Use one
SAM and release one SAH per methyl group. Use the mono- and dimethyl stocks
of l07_aebp2. Treat the pooled downstream mark as terminal, as in l07_uty.
The same intermediate can be acted on by either complex or other writers.
Count three transfers, possibly by different enzymes, to reach the terminal
signal from a previously unmodified site. Each stage publishes an extent.

Lee et al., Mol Cell, PMC5949877, report a stronger inducible trimethylation
response with EZH2 in a mouse stem-cell context. Transfer only the ordering
of the gains. The assumed common basal kinetics, saturation and reader
response are illustrative. CPX-2320 and CPX-2329 are inferred rosters.
Nuclear SAM, SAH and the intermediate sites retain their existing ownership.
Other writers and net demethylation may still use coarser state changes.
"""

from cellmodel import Component, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_aebp2 import me1, me2
from runs.contributions.l07_kmt2a import sah, sam
from runs.nuclear_inventory import bound1, bound2, marked, unmarked


class DistributiveWriter(Component):
    source = __doc__
    catalyst: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    terminal: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    donor_half = parameter(1 * U, within=(0.001, 1000))
    substrate_scale = parameter(1 * U, within=(0.001, 1000))
    reader_half = parameter(1 * U, within=(0.001, 1000))
    final_weight = parameter(0.5, nonnegative=True)
    gain = parameter(0, nonnegative=True)
    _flux = activity * catalyst * donor / (donor_half + donor) / (
        1 + (site + mono + di) / substrate_scale
    )
    _boost = 1 + gain * terminal / (reader_half + terminal)
    first = cycle(
        rate=_flux * site, per_cycle=[move(1, site, mono), move(1, donor, spent)],
        publish_extent=True,
    )
    second = cycle(
        rate=_flux * mono, per_cycle=[move(1, mono, di), move(1, donor, spent)],
        publish_extent=True,
    )
    third = cycle(
        rate=_flux * di * final_weight * _boost,
        per_cycle=[move(1, di, terminal), move(1, donor, spent)],
        publish_extent=True,
    )


def writers():
    """Preserve variant-specific activity keys and share both SAM and sites."""
    return tuple(
        DistributiveWriter(
            catalyst=complexed, site=unmarked, mono=me1, di=me2, terminal=marked,
            donor=sam, spent=sah, gain=boost,
        ).named(name)
        for name, complexed, boost in (
            ("mark_2320", bound1, 0),
            ("mark_2329", bound2, 2),
        )
    )
