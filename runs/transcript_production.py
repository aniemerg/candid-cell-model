"""Gene-resolved use of Pol II, U2 and NXF1 by coding transcripts.

Use nuclear inventory stocks and the same synthetic chromatin gate as the
other Pol II clients. This route takes one free polymerase and does not also
count an RNA from the pooled productive state. Nucleotides are buffered
unless the locus is selected in transcript_substrates.USE_NTP. The
terminal wait represents residual processing, allowing earlier splicing to
overlap elongation. CPX-891 motivates a pause. The CDK9 reference partition
is the one in accessibility.Elongation. Processing and export are reductions
of the U2AF recruitment and TREX/TAP routes (PMIDs 31025937 and 22893130).
RNA release returns the export pair immediately, omitting carrier transport.

Some loci use the time required to transcribe the final exon as a window
for resolving a last intron. Assume a memoryless processing step during
that time. The nominal processing rate sets the completion probability.
Weight the fast exit by free U2 at release, approximating its availability
throughout the window. These events neither reserve a second polymerase
nor incur the subsequent processing wait. Early U2 occupancy and the
end-maturation time of this fraction are unresolved. Add the finish and
finish_spliced extents for polymerase returns on these transcripts.

The reference delay uses transcript span from the hg38 RefSeq Select table,
including introns. Assume one local T corresponds to ten minutes, and borrow
a human Pol II velocity of 1.5 kb/min (PMID 24714810). The 1 and 2 kb/min
alternatives are sensitivity assumptions. No gene-specific polymerase speed,
spliceosome identity, locus affinity or absolute initiation rate was measured
here. Weights based on HPA RNA abundance describe a conditional drive at
reference activity. They do not determine steady-state RNA or protein levels.
"""

from math import expm1

from cellmodel import (
    Component, Stock, T, U, cycle, flow, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.nuclear_inventory import cell, nucleus


def locus(gene, key, message, drive, settings, start):
    """Construct exactly one nuclear source instead of external message arrival."""
    from runs import accessibility as chromatin
    from runs import transcript_substrates as ntp
    from runs.export_inventory import REFERENCE_CHANNELS, channel, pair
    from runs.contributions.l04_u2af import free_u2

    (refseq, span, exons, mature_nt, velocity, stages, release_speed,
     handling, processing_speed, export_mode, passage_speed, *window) = settings
    terminal = window[0] if window else 0
    profile = ntp.selection(gene, refseq, span, stages)
    probability = -expm1(-processing_speed * terminal / (velocity * 10_000))
    waiting_rate = (velocity * 10_000 * stages / span) / T
    occupied = handling == "occupied"
    spliced = exons > 1
    parallel = export_mode == "parallel"

    def new(suffix):
        amount = cell.stock(nucleus, key + suffix, U)
        start[amount] = 0 * U
        return amount

    class CodingTranscript(Component):
        source = (
            f"{gene} {refseq}. {span} nt span, {exons} exon(s), {mature_nt} nt mature. "
            f"Use {stages} lag stage(s) at {velocity} kb/min, {handling} processing, "
            f"{export_mode} export. See runs.transcript_production for assumptions."
            + (" Pay for NTPs as in runs.transcript_substrates." if profile else "")
        )
        opened: Stock = reads_amount(U)
        closed: Stock = reads_amount(U)
        core: Stock = reads_amount(U)
        mediator: Stock = reads_amount(U)
        kinase: Stock = reads_amount(U)
        recruited: Stock = reads_amount(U)
        paused: Stock = reads_amount(U)
        if stages == 2:
            first: Stock = reads_amount(U)
        finishing: Stock = reads_amount(U)
        precursor: Stock = reads_amount(U)
        if spliced:
            u2: Stock = reads_amount(U)
        if occupied:
            processing: Stock = reads_amount(U)
        mature: Stock = reads_amount(U)
        receptor: Stock = reads_amount(U)
        loaded: Stock = reads_amount(U)
        channel: Stock = reads_amount(U)
        message: Stock = reads_amount(U)
        rate = parameter(0 * U / T, nonnegative=True)
        reference = parameter(1 * U, within=(0.001, 1000))
        release_rate = parameter(release_speed / T, nonnegative=True)
        advance = parameter(waiting_rate, nonnegative=True)
        if profile:
            a_ntp: Stock = reads_amount(U)
            c_ntp: Stock = reads_amount(U)
            g_ntp: Stock = reads_amount(U)
            u_ntp: Stock = reads_amount(U)
            returned: Stock = reads_amount(U)
            ntp_half = parameter(profile[2] * U, within=(0.001, 1000))
            _pools = (a_ntp, c_ntp, g_ntp, u_ntp)
            _last_speed = ntp.speed(profile, stages - 1, advance, ntp_half, _pools)
        else:
            _last_speed = advance
        mature_rate = parameter(processing_speed / T, nonnegative=True)
        encounter = parameter(1 / (U * T), nonnegative=True)
        passage = parameter(passage_speed / T, nonnegative=True)

        # Normalized to one free core and mediator at 1 U. Neither
        # chromatin nor catalytic factors are transported with the RNA.
        _gate = opened / (opened + closed + reference)
        _mediator = 2 * mediator / (reference + mediator)
        recruit = flow(source=core, target=paused,
                       rate=rate * core / reference * _gate * _mediator, publish_total=True)
        _release = release_rate * (
            (1 - chromatin.t2b_fraction) + (kinase + recruited) / reference
        ) * paused
        if stages == 2:
            release = flow(source=paused, target=first, rate=_release)
            if profile:
                proceed = cycle(
                    rate=ntp.speed(profile, 0, advance, ntp_half, _pools) * first,
                    per_cycle=[move(1, first, finishing), *ntp.payment(profile, 0, _pools, returned)],
                    publish_extent=True,
                )
            else:
                proceed = flow(source=first, target=finishing, rate=advance * first)
        else:
            release = flow(source=paused, target=finishing, rate=_release)
        if terminal and spliced:
            opportunity = parameter(probability, within=(0, 1))
            _chance = ntp.window.of(opportunity, advance, _last_speed) if profile else opportunity
            _early = _chance * u2 / (u2 + reference)
            _pending = _last_speed * finishing * (1 - _early)
            exits = share(finishing, capacity=_last_speed * finishing, grant=proportional)
            finish_spliced = cycle(
                rate=_last_speed * finishing * _early,
                per_cycle=[move(1, finishing, core), form(1, mature),
                           *(ntp.payment(profile, stages - 1, _pools, returned) if profile else ())],
                publish_extent=True,
            )
        else:
            _pending = _last_speed * finishing
        finish = cycle(
            rate=_pending,
            per_cycle=[move(1, finishing, core), form(1, precursor),
                       *(ntp.payment(profile, stages - 1, _pools, returned) if profile else ())],
            publish_extent=True,
        )
        if occupied:
            recruit_u2 = cycle(
                rate=encounter * u2 * precursor,
                per_cycle=[spend(1, u2), spend(1, precursor), form(1, processing)],
            )
            resolve = cycle(
                rate=mature_rate * processing,
                per_cycle=[spend(1, processing), form(1, u2), form(1, mature)],
                publish_extent=True,
            )
        elif spliced:
            resolve = flow(source=precursor, target=mature,
                           rate=mature_rate * precursor * u2 / (u2 + reference))
        else:
            resolve = flow(source=precursor, target=mature, rate=mature_rate * precursor)

        bind = cycle(
            rate=encounter * receptor * mature,
            per_cycle=[spend(1, receptor), spend(1, mature), form(1, loaded)],
        )
        # Share the actual channel stock. Keep the reference fixed to the
        # nominal background even if XPOT transit is independently varied.
        _channels = (REFERENCE_CHANNELS + channel) / REFERENCE_CHANNELS
        deliver = cycle(
            rate=passage * loaded * _channels,
            per_cycle=[spend(1, loaded), form(1, receptor), form(1, message)],
            publish_extent=True,
        )
        if parallel:
            # Effective alternative export includes unrepresented carriers.
            # This is a second fate of the same RNA. It cannot be exported twice.
            ceiling = parameter(2 / T, nonnegative=True)
            access = share(mature, capacity=ceiling * mature, grant=proportional)
            background = parameter(0.25 / T, nonnegative=True)
            alternate = flow(source=mature, target=message,
                             rate=background * mature * _channels, publish_total=True)

    inputs = {}
    if profile:
        from runs.nucleotide_pools import atp_c, ctp, gtp, utp, ppi
        inputs.update(a_ntp=atp_c, c_ntp=ctp, g_ntp=gtp, u_ntp=utp, returned=ppi)
    if stages == 2:
        inputs["first"] = new("early_pol_ii")
    if spliced:
        inputs["u2"] = free_u2
    if occupied:
        inputs["processing"] = new("u2_precursor")
    return CodingTranscript(
        opened=chromatin.opened, closed=chromatin.closed, core=chromatin.free,
        mediator=chromatin.free_mediator, kinase=chromatin.active_t2b,
        recruited=chromatin.brd4_bound, rate=drive,
        paused=new("paused_pol_ii"), finishing=new("elongating_pol_ii"),
        precursor=new("precursor_rna"), mature=new("mature_rna"),
        receptor=pair, loaded=new("export_bound_rna"),
        channel=channel, message=message, **inputs,
    ).named(key + "entry")
