"""UPB-P62328-P68133. Thymosin beta-4 also sequesters skeletal alpha-actin.

PMID 1627561 (Weber et al. 1992, Biochemistry 31:6179; muscle and
platelet actin in physiological salt). Thymosin beta-4 forms a 1:1
complex with monomeric actin, the complex elongates neither filament
end, calcium does not change the affinity, and sequestration is the
only role found. Measured Kd 0.4 to 0.7 micromolar for platelet
actin. The abstract gives no number for muscle actin. The listed
record, PMID 23009842, is a structural study of the actin D-loop and
adds no sequestration data.

The one thymosin pool of l12_tmsb4x held only ACTB. Let the same free
TMSB4X hold ATP-loaded ACTA1 of l12_acta1 in an optional developing
skeletal muscle pulse. Held monomer is out of reach of N-RAP scaffold
assembly (l12_acta1) and LMOD3 nucleation (l01_lmod3) until released.

Either supply can limit: thymosin sets how much ACTA1 is held back,
and ACTA1 takes thymosin from the ACTB reserve, which frees ACTB for
profilin handoff and barbed-end growth. Compare N-RAP assembly extent
and the ACTB reserve across TMSB4X at fixed ACTA1, and across ACTA1
at fixed TMSB4X. Profilin exchange on the ACTA1 complex and binding
to ADP-loaded ACTA1 are unknown here, not zero.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l12_acta1 import loaded
from runs.contributions.l12_tmsb4x import ThymosinCapture, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SkeletalReserve(ThymosinCapture):
    source = (
        "PMID 1627561: 1:1 binding and no elongation by the complex "
        "are measured. Equal affinity for ACTA1 and ACTB is assumed, "
        "since no muscle actin Kd was read. Borrow the l12_tmsb4x "
        "values of 1/(U T) capture and 0.5/T escape, with no mapping "
        "of micromolar to U."
    )


held = cell.stock(cytosol, "tmsb4x_acta1_atp", U)
parts: tuple[Component, ...] = (
    SkeletalReserve(monomer=loaded, binder=free,
                    complex_pool=held).named("l12_tmsb4x_acta1_reserve"),
)
# Held counts one ACTA1 with its ATP and one TMSB4X. No nucleotide is
# hydrolyzed or exchanged while held.
start: dict[Stock, Quantity] = {held: 0 * U}
