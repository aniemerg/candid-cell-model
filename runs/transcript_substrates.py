"""Optional Pol II costs for selected human coding loci.

Set USE_NTP to a set of symbols before building a fresh cell. This
changes only explicit transcription. It cannot turn on a gene or an
RNA source. With an empty set the original buffered model remains.

The complete hg38 RefSeq Select span, including introns, sets the
number of incorporated residues. UCSC gc5BaseBw (13 January 2014)
gives GC percentages in five-base windows. Weight each window by its
overlap with the span or its two halves in transcriptional order.
Round GC to a whole count per segment and divide GC and AU as evenly
as possible. Give an odd remainder to G or A. Individual counts are
estimates. No sequence or transcript-specific nucleotide bias is used.
The source dimensions are in runs.transcript_parameters.

EC 2.7.7.6 describes extension by one NTP with PPi release. Assume
the first NTP starts the chain with its triphosphate intact. For a
primary transcript of length L the total is L NTP and L-1 PPi. Charge
each segment once on completing it. These are coarse stoichiometric
transactions, not nucleotide-by-nucleotide events. A partly completed
two-stage transcript retains the already spent nucleotides through the
second wait. No aborts, splicing costs, tail, cap or downstream salvage
are inferred. Assume fast exchange between nucleus and cytosol.

Dangkulwanich et al., eLife 2013, doi:10.7554/eLife.00971 Fig. 2D,
report 39 ± 12 µM apparent Km for pause-free wild-type yeast Pol II
when varying NTPs together. Use 27, 39 or 51 µM for a sensitivity
comparison at assumed 100 µM/U. Transfer to human transcription and
unequal substrate pools is hypothetical. Serial waiting adds expected
waits by incorporation fraction. The minimum model gives every step
the rate of the most limiting required nucleotide. Matched scaling
recovers the original velocity at one U of each nucleotide. Ceiling
scaling treats that velocity as the abundant-substrate limit.

Rows contain the public accession, one or two (A,C,G,U) estimates,
effective half-amount in U, unequal-pool law and scaling choice.
"""

from math import expm1, log1p
from cellmodel import Quantity, U, form, function, spend


USE_NTP: frozenset[str] = frozenset()
REQUIREMENTS = {
    'AARS1': ('NM_001605.3', ((9405, 9200, 9200, 9404),), 0.39, 'serial', 'matched'),
    'ADSL': ('NM_000026.4', ((3082, 2635, 2635, 3082), (3176, 2541, 2541, 3176)), 0.39, 'serial', 'ceiling'),
    'DNAJC10': ('NM_018981.4', ((24915, 14189, 14189, 24915),), 0.39, 'serial', 'matched'),
    'EIF5B': ('NM_015904.4', ((9750, 6234, 6235, 9750), (9921, 6063, 6064, 9921)), 0.39, 'serial', 'ceiling'),
    'EPOP': ('NM_001130677.2', ((585, 1043, 1043, 584),), 0.39, 'serial', 'matched'),
    'EZH1': ('NM_001991.5', ((12213, 10170, 10170, 12213),), 0.39, 'serial', 'ceiling'),
    'GMPS': ('NM_003875.3', ((11207, 7136, 7136, 11206), (11237, 7106, 7106, 11237)), 0.39, 'serial', 'ceiling'),
    'HAUS1': ('NM_138443.4', ((7035, 4940, 4940, 7034),), 0.39, 'serial', 'ceiling'),
    'HGD': ('NM_000187.4', ((8012, 5505, 5506, 8011), (7872, 5645, 5645, 7872)), 0.39, 'serial', 'matched'),
    'HPRT1': ('NM_000194.3', ((12346, 7906, 7906, 12346),), 0.39, 'serial', 'ceiling'),
    'MARS1': ('NM_004990.4', ((7418, 6874, 6875, 7418),), 0.39, 'serial', 'ceiling'),
    'MTF2': ('NM_007358.4', ((18733, 11164, 11165, 18732),), 0.39, 'serial', 'matched'),
    'NADK': ('NM_023018.5', ((6390, 7230, 7230, 6389),), 0.39, 'serial', 'ceiling'),
    'NADK2': ('NM_001085411.3', ((15842, 8826, 8827, 15842),), 0.39, 'serial', 'ceiling'),
    'PDE3A': ('NM_000921.5', ((51241, 28770, 28771, 51241), (51269, 28743, 28744, 51268)), 0.39, 'serial', 'ceiling'),
    'PHF19': ('NM_015651.3', ((5015, 5754, 5754, 5015),), 0.39, 'serial', 'matched'),
    'PRPF31': ('NM_015629.4', ((3426, 4554, 4555, 3425),), 0.39, 'serial', 'matched'),
    'SHMT1': ('NM_004169.5', ((8940, 8899, 8900, 8939),), 0.39, 'serial', 'ceiling'),
    'SHQ1': ('NM_018130.3', ((15280, 9512, 9513, 15279), (14884, 9909, 9909, 14883)), 0.39, 'serial', 'matched'),
    'SUZ12': ('NM_015355.4', ((18886, 13130, 13130, 18886),), 0.39, 'serial', 'ceiling'),
    'TRMT10A': ('NM_001134665.3', ((5628, 3037, 3037, 5627),), 0.39, 'serial', 'ceiling'),
    'UMPS': ('NM_000373.4', ((5394, 4017, 4017, 5394),), 0.39, 'serial', 'ceiling'),
    'VPS26A': ('NM_004896.5', ((15191, 9927, 9927, 15190),), 0.39, 'serial', 'matched'),
}


def selection(gene, reference, span, stages):
    if gene not in USE_NTP:
        return None
    profile = REQUIREMENTS[gene]
    ref, counts, _, _, _ = profile
    if ref != reference or len(counts) != stages or sum(map(sum, counts)) != span:
        raise ValueError(f"{gene} nucleotide demand differs from its transcription span")
    return profile


def speed(profile, index, nominal, half, amounts):
    """Combine four nonnegative substrate responses without a zero denominator."""
    _, segments, _, rule, scaling = profile
    counts = segments[index]

    @function(units_of="rate")
    def limited(rate: Quantity, k: Quantity, a: Quantity, c: Quantity,
                g: Quantity, u: Quantity) -> Quantity:
        pools = (a, c, g, u)
        if any(n and q.value <= 0 for n, q in zip(counts, pools)):
            return 0 * rate
        if rule == "serial":
            wait = sum(n * k.value / q.value for n, q in zip(counts, pools) if n) / sum(counts)
        else:
            wait = k.value / min(q.value for n, q in zip(counts, pools) if n)
        factor = 1 + k.value if scaling == "matched" else 1
        return rate * (factor / (1 + wait))

    return limited.of(nominal, half, *amounts)


@function(units_of="reference")
def window(reference: Quantity, nominal: Quantity, effective: Quantity) -> Quantity:
    """Rescale the terminal processing time with the requested elongation speed."""
    if reference.value <= 0 or nominal.value <= 0 or effective.value <= 0:
        return 0 * reference
    if reference.value >= 1:
        return reference
    ratio = float(nominal.value / effective.value)
    return -expm1(log1p(-float(reference.value)) * ratio) * (U / U)


def payment(profile, index, amounts, ppi):
    """Return a new set of legs for just one of the competing completion routes."""
    counts = profile[1][index]
    released = sum(counts) - int(index == 0)
    return [*(spend(n, stock) for n, stock in zip(counts, amounts) if n), form(released, ppi)]
