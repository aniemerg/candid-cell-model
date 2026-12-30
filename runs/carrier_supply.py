"""Optional finite pulses of elongation-factor messages.

Before loading contributions in a fresh cell, include the desired installed
symbols in PULSES. A pulse has a finite initial cohort, no ongoing RNA
influx and no initially engaged ribosomes. Selection leaves all pre-existing
factor amounts and losses in place. Unselected factors use their original
routes. The EEF2 choice also excludes its effective mature supply.
"""

PULSES: frozenset[str] = frozenset()


def pulse(gene, precursor, *, residues, ncpm, half_hours, endogenous, rapid_clearance):
    """Release one complete chain into the existing precursor on each return."""
    from cellmodel import T, U
    from runs.contributions import translation as tr
    from runs.expression_inventory import cytosol
    from runs.expression_sources import Birth
    from runs.nuclear_inventory import cell

    key = gene.lower() + "_precursor_pulse_"
    message = cell.stock(cytosol, key + "mrna", U)
    inactive = cell.stock(cytosol, key + "inactive_mrna", U)
    engaged = cell.stock(cytosol, key + "ribosomes", U)

    # Human Protein Atlas RNA single cell type, hepatocytes, nCPM.
    # Assume one U of initially accessible message per million nCPM,
    # retaining the whole transcriptome denominator. Accessibility,
    # absolute molecule counts and transfer between cell types are uncertain.
    start = {message: (ncpm / 1_000_000) * U, inactive: 0 * U, engaged: 0 * U}

    # Match the total active plus inactive RNA half-life, starting with
    # all RNA competent. With x = shortening * elapsed time, the two-stage
    # survival is (r exp(-x) - exp(-r x))/(r - 1), or (1+x) exp(-x) at
    # r = 1. Each x below solves survival = 0.5 for the chosen ratio r of
    # clearance to inactivation. An inactive message cannot recruit again.
    # The split is illustrative. Assume 600 seconds per T as in the
    # length-based elongation comparison, hence 6 T per hour.
    if rapid_clearance:
        ratio, x = 10, 0.798431973701074
    else:
        ratio, x = 1, 1.6783469900166603
    shortening = (x / (6 * half_hours)) / T
    decay = tr.MessageDecay(
        message=message, inactive=inactive,
        shortening=shortening, clearance=ratio * shortening,
    ).named(key + "decay")

    # Borrow human measurements as matched examples. Elongation speed
    # and initiation efficiency for this particular factor are unknown.
    if endogenous:
        # Pichon et al., J Cell Biol 2016, PMID 27597760 Fig. 5.
        # HeLa POLR2A, 13.8 residues/s and 1.3 ribosomes per coding kb.
        # Assuming uniform traffic, density times travel speed gives
        # successful starts per second per competent message.
        speed = 13.8
        starts = 1.3 * (3 * speed / 1000)
    else:
        # Morisaki et al., Science 2016, PMID 27313040, U2OS reporters.
        # About 10 residues/s and one start per 30 seconds.
        speed = 10.0
        starts = 1 / 30

    # Assume the reference start frequency at 1 U free ribosomes before
    # their existing common allocation. The exponential residence has mean
    # length/speed seconds. An already engaged ribosome can finish after
    # message inactivation. Each completion returns that ribosome once.
    translated = tr.Translation(
        message=message, free=tr.free, engaged=engaged, product=precursor,
        loading=(600 * starts) / (U * T),
        turnover=(600 * speed / residues) / T,
    ).named(key + "translate")
    return Birth((decay, translated), start, message=message, translation=translated)
