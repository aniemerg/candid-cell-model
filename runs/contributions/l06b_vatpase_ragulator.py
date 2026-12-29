"""The V-ATPase is what makes Ragulator's action on RagC amino-acid-dependent.

R-HSA-9645598, "Amino acids regulate mTORC1", annotates the V0 and V1
subunits ATP6V0B, ATP6V0D1, ATP6V0D2, ATP6V0E1, ATP6V0E2 and ATP6V1B1 as
the catalyst group of the Rag nucleotide switch. Two modules that already
carry that switch set the group aside in so many words:
l08_ragulator_ragc, "The V-ATPase members of the Reactome catalyst set are
not required by the cited experiment and are not read here", and
l10_slc38a9_raga, "Ragulator tethering and the V-ATPase members of the
Reactome complex are not read." Both are right about their own cited
experiment, which used purified proteins with no pump present. This module
supplies the missing cellular regulator rather than a second route for the
same chemistry, so the answer to the claim question is: what limits the
step in a cell is not GTP but the engaged pump together with lumenal amino
acid, and the product RagC-GDP is the form the RaptorAccess gate of
l11_rragc reads to put mTORC1 on the membrane.

Evidence
- Zoncu, Bar-Peled, Efeyan, Wang, Sancak and Sabatini, Science 334, 678
  (2011), "mTORC1 senses lysosomal amino acids through an inside-out
  mechanism that requires the vacuolar H+-ATPase". Human cells: the
  V-ATPase V0 sector interacts with Ragulator; the interaction is
  measurably weakened by amino acids; pharmacological and genetic loss of
  the V-ATPase blocks amino-acid-induced Rag nucleotide loading and
  mTORC1 translocation, and the interaction does not require proton
  transport itself. Those are the two facts wired below: a reversible,
  amino-acid-weakened engagement, and a signaling increment that exists
  only while the pump is there.
- Bar-Peled, Schweitzer, Zoncu and Sabatini, Cell 150, 1196 (2012),
  "Ragulator is a GEF for the Rag GTPases that signal amino acid levels
  to mTORC1": the engaged Ragulator, not the free pentamer, is the
  signaling unit at the lysosomal surface.
- Shen and Sabatini, PMID 30181260, purified proteins, already carried by
  l08_ragulator_ragc: Ragulator alone ejects GTP from RagC with no pump
  and no amino acid. That measurement is why the gate below is a strictly
  additive increment on their flow and never reduces it. The intrinsic
  activity is real; only the stimulated part needs the pump.
- Packet datum, Mathieson et al., PMID 29449567, Data 2 row 437:
  ATP6V0D1 half-life 50.4 and 46.5 h in non-dividing primary human
  hepatocytes, two replicates, gene level. Read only as support that the
  assembled pump is long-lived relative to this pulse, consistent with
  the 10 T assembled lifetime l09_atp6v0e1 already owns. No mapping from
  hours to T exists here and no loss is added, so the existing owner of
  pump degradation stays the only one.

Measured, borrowed, assumed
- Measured: that V0 and Ragulator interact, that amino acids weaken the
  interaction, that removing the V-ATPase blocks amino-acid-stimulated
  Rag signaling, and that pump activity is not needed for the contact.
- Borrowed: 1/(U T) association and 2 T residence, the scale l11_rragc
  and l10_slc38a9_raga use for this cohort; the 1 U half response to
  lumenal arginine assumed by l10_slc38a9_raga, reused unchanged so the
  two amino-acid-sensing branches respond on the same scale.
- Assumed: a threefold weakening of the engagement at saturating amino
  acid and a threefold maximum stimulation of ejection, with a 0.2 U half
  effect in engaged Ragulator. No rate is transferred from Zoncu et al.,
  which reported direction and requirement, not kinetics. These three are
  the first values to replace. The arginine pool stands in for lumenal
  amino acid in general, as l10_slc38a9_raga's sensing term already does.

Material and what another component sees
Free Ragulator is spent into the engaged state and returned on release, so
the pentamer is conserved; its allocation policy stays with its owner,
l11_arl5b. The pump is read and retained, never withdrawn: a
Ragulator-engaged V-ATPase still transports protons, so nothing is taken
from l09_atp6v0e1's acidification or from the pump-dependent steps in
l11_ptpn1, l08_ldl_release and l11_ap2m1. One engaged Ragulator per pump
is implied but not counted on the pump side, which is the approximation a
fixed, read-only catalyst absorbs here.

Engagement therefore moves Ragulator in two directions at once, which is
the point. While engaged it is withheld from the free pool that
l08_ragulator_ragc reads for its intrinsic ejection and that l11_arl5b
reads for ARL5B exchange, so at low amino acid, where the contact is
strongest, RagC-GTP persists. Raising lumenal arginine both weakens the
contact and switches the remaining engaged pentamers into the stimulated
state, so RagC-GDP rises, the RaptorAccess gate in l11_rragc passes more
soluble mTORC1 to the surface pool of l06_gator, and everything that reads
surface mTORC1 follows. FLCN-FNIP in l11_rragc and l09_rragd stays the
other, independent route to the same RagC-GDP product.

The only assembled V-ATPase cohort in the cell is
recycling_endosome_v_atpase in l09_atp6v0e1. It is the same holoenzyme
built by the same biogenesis route as the lysosomal pump, so it is read
here as the available assembled V-ATPase rather than declaring a second
pump pool; the compartment label is the approximation. It starts at 0 U,
so the default Rag balance and l08_ragulator_ragc's default are unchanged
and this module is silent until a pump cohort is supplied. Cytosol stands
for the cytoplasmic face of the lysosome, as in l06_gator.

Comparison, once execution returns: at fixed FLCN-FNIP, supply a pump
cohort and sweep lumenal arginine from 0 to 4 U. Follow engaged Ragulator,
free Ragulator, RagC-GDP, surface mTORC1, and ARL5B-GTP as the competing
reader of the same pentamer. Then repeat with no pump to confirm the
increment disappears while the intrinsic ejection remains.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter,
    reads_amount, reads_flow, spend,
)
from runs.contributions import l08_ragulator_ragc as rr
from runs.contributions.l09_atp6v0e1 import pump
from runs.contributions.l09_tm4sf5 import lumen as arginine
from runs.contributions.l11_arl5b import gef as ragulator
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PumpEngagement(Component):
    source = (
        "Zoncu et al., Science 334, 678 (2011). Direction and the "
        "amino-acid-weakened contact are measured; no rate is reported, so "
        "borrow the 1/(U T) association and 2 T residence this cohort uses "
        "in l11_rragc and l10_slc38a9_raga, and assume a threefold release "
        "gain at saturating amino acid with the 1 U half response "
        "l10_slc38a9_raga assumes for lumenal arginine. The pump is a "
        "retained, read-only catalyst: the contact does not require proton "
        "transport and does not withdraw the pump from it, so one engaged "
        "pentamer per pump is implied but not debited. Amino acid is read "
        "in the lumen and not consumed, as in l10_slc38a9_raga."
    )
    catalyst: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    weaken = parameter(3, nonnegative=True)
    half = parameter(1 * U, nonnegative=True)
    dock = cycle(
        rate=binding * catalyst * free,
        per_cycle=[spend(1, free), form(1, engaged)],
    )
    undock = cycle(
        rate=release * engaged * (1 + weaken * signal / (half + signal)),
        per_cycle=[spend(1, engaged), form(1, free)],
        publish_extent=True,
    )


class SignalingIncrement(Component):
    source = (
        "Zoncu et al., Science 334, 678 (2011) for the requirement, Shen "
        "and Sabatini PMID 30181260 for the pump-free intrinsic activity "
        "that l08_ragulator_ragc already carries. The increment is strictly "
        "additive on that flow, so removing the pump or the amino acid "
        "leaves the measured in vitro activity and never less. Assume a "
        "threefold maximum stimulation with a 0.2 U half effect in engaged "
        "Ragulator and the same 1 U lumenal half response as the "
        "engagement above. This one factor absorbs the conformational step "
        "between contact and nucleotide handling, which no experiment here "
        "resolves into states."
    )
    eject: Flow = reads_flow(U / T)
    engaged: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    gain = parameter(3, nonnegative=True)
    poised = parameter(0.2 * U, nonnegative=True)
    half = parameter(1 * U, nonnegative=True)
    stimulate = control(
        target=eject,
        replace=eject.baseline * (
            1 + gain * engaged / (poised + engaged) * signal / (half + signal)
        ),
    )


# One new stock: Ragulator held on the V0 sector. Its starting amount is
# zero because the pump cohort it needs starts at zero.
engaged = cell.stock(cytosol, "pump_engaged_ragulator", U)
ejection, = (part for part in rr.parts if isinstance(part, rr.GtpEjection))
parts: tuple[Component, ...] = (
    PumpEngagement(catalyst=pump, free=ragulator, engaged=engaged,
                   signal=arginine).named("l06b_vatpase_ragulator_engagement"),
    SignalingIncrement(eject=ejection.eject, engaged=engaged,
                       signal=arginine).named("l06b_vatpase_ragulator_gate"),
)
start: dict[Stock, Quantity] = {engaged: 0 * U}
