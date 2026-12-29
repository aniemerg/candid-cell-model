"""R-HSA-9640167. Put the pump behind the RagA/B nucleotide switch too.

The record is the RRAGA,B GDP-for-GTP exchange, and the catalyst group
Reactome gives it is a set of V-ATPase subunits: ATP6V0B, ATP6V0D1,
ATP6V0D2, ATP6V0E1, ATP6V0E2 and ATP6V1B1. Two modules carry the
chemistry and both set that group aside in so many words.
l10_slc38a9_raga builds the catalysed RagA/B limb from arginine-bound
SLC38A9 and ends its source with "Ragulator tethering and the V-ATPase
members of the Reactome complex are not read", and l06_gator carries only
the 0.4/T spontaneous reload. l06b_vatpase_ragulator already supplied the
missing regulator for the other limb, RagC, by holding Ragulator on the
V0 sector and adding a strictly additive stimulation to the measured
pump-free ejection. This file does the same thing for the RagA/B limb,
which is the limb the record is filed under, using the same engaged
Ragulator and the same lumenal signal rather than a second pump contact.

Why additive. PMID 30181260 (Shen and Sabatini) measured the SLC38A9
conversion of RagA from GDP to GTP with purified proteins, no pump and
no Ragulator present, and l10_slc38a9_raga is built from exactly that.
Zoncu et al., Science 334, 678 (2011), in human cells, found that
pharmacological and genetic loss of the V-ATPase blocks
amino-acid-induced Rag nucleotide loading and mTORC1 translocation, and
that the V0-Ragulator contact does not require proton transport. Both
are true, so the pump cannot be made a requirement of the purified
activity: the stimulated part is a second, parallel departure route that
disappears with the pump or the amino acid and never subtracts from the
intrinsic one. That is the same reading l06b_vatpase_ragulator gives for
RagC, and the two limbs now answer the pump on the same terms.

Evidence by kind. Measured: the requirement and the amino-acid-weakened,
transport-independent contact from Zoncu et al.; the intrinsic
SLC38A9 exchange and the poor binding of RagA-GTP from PMID 30181260;
Bar-Peled et al., Cell 150, 1196 (2012), that the engaged Ragulator
rather than the free pentamer is the signaling unit. Borrowed: the whole
gate. The threefold maximum stimulation, the 0.2 U half effect in
engaged Ragulator and the 1 U lumenal half response are the three values
l06b_vatpase_ragulator assumes, reused unchanged so the two limbs
respond on one scale, and the stimulated rate is set to three times the
1/T intrinsic departure of l10_slc38a9_raga, which is what a threefold
maximum means for a parallel route. Assumed: that one engaged Ragulator
can serve the SLC38A9-held heterodimer without being withdrawn from the
RagC gate, so the pentamer is read and retained here and l06b keeps the
only account of its engagement; that the stimulated departure releases
the carrier exactly as the intrinsic one does, since PMID 30181260's
reason for departure is the nucleotide state and not the pump. Unknown,
not zero: no rate for the stimulated step is reported anywhere, and the
conformational step between the V0 contact and nucleotide handling is
absorbed into the one gain factor, as l06b states for its own.

What changes and who sees it. The SLC38A9-held RagA/B-GDP complex is
drawn faster, so RagA/B-GDP falls and the RagA/B-GTP pool of l06_gator
rises, with the carrier returning to the l09_ppt1 pool each time to take
another heterodimer or carry leucine out. More RagA/B-GTP means more
mTORC1 on the lysosomal surface, so everything downstream of surface
mTORC1 follows, and GATOR1 in l09_depdc5 and the RNF152 capture in
l09_raga compete for the same GDP heterodimer from the other side. The
held complex already carries its allocation policy in l10_slc38a9_raga
and the carrier keeps its sharing in l09_tm4sf5, so no policy is added.

Silent by default. Engaged Ragulator is zero until l06b_vatpase_ragulator
is given a pump cohort, which is itself zero until l09_atp6v0e1 supplies
one, and lumenal arginine starts at zero in l09_tm4sf5. So the default
Rag balance and the l10_slc38a9_raga default are unchanged and this file
adds nothing until a pump and an amino acid are supplied. Those zeros are
scenario choices, not claims of absence.

Comparison, once execution returns: at fixed GATOR1 and SLC38A9, supply a
pump cohort and sweep lumenal arginine from 0 to 4 U, following the held
complex, RagA/B-GTP, surface mTORC1 and, on the other limb, RagC-GDP.
Then repeat with no pump to confirm that the increment disappears while
the purified-protein exchange remains. Count one heterodimer and one
carrier per complex, as its owner requires. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_gator import gtp as rag_gtp
from runs.contributions.l06b_vatpase_ragulator import engaged
from runs.contributions.l09_ppt1 import carrier
from runs.contributions.l09_tm4sf5 import lumen as arginine
from runs.contributions.l10_slc38a9_raga import held


class PumpStimulatedDeparture(Component):
    source = (
        "Zoncu et al., Science 334, 678 (2011) for the V-ATPase "
        "requirement in cells and PMID 30181260 for the pump-free "
        "intrinsic exchange that l10_slc38a9_raga carries. A parallel "
        "departure route, strictly additive on that one, so removing the "
        "pump or the amino acid leaves the measured activity and never "
        "less. Borrow the threefold maximum, 0.2 U half effect in engaged "
        "Ragulator and 1 U lumenal half response of "
        "l06b_vatpase_ragulator, giving 3/T against its 1/T intrinsic "
        "departure at saturation. Engaged Ragulator and lumenal arginine "
        "are read and neither is consumed, so l06b keeps the only account "
        "of the pentamer and the amino acid stays a lumenal signal."
    )
    engaged: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    gain = parameter(3 / T, nonnegative=True)
    poised = parameter(0.2 * U, nonnegative=True)
    half = parameter(1 * U, nonnegative=True)
    stimulate = cycle(
        rate=gain * complex_ * engaged / (poised + engaged) * signal / (half + signal),
        per_cycle=[move(1, complex_, loaded), form(1, carrier)],
        publish_extent=True,
    )


# No new stock: the engaged pentamer, the held complex, the carrier, the
# loaded heterodimer and the lumenal signal are all declared elsewhere,
# so this file declares nothing and starts nothing.
parts: tuple[Component, ...] = (
    PumpStimulatedDeparture(engaged=engaged, signal=arginine, complex_=held, loaded=rag_gtp,
                            carrier=carrier).named("l08b_vatpase_raga_gate"),
)
start: dict[Stock, Quantity] = {}
