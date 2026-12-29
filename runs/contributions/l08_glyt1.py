"""GlyT1 is the half of R-HSA-444120 this cell was missing, and the
stoichiometry is why it can also run backwards.

R-HSA-444120 (Reactome human release 99): SLC6A5,9 cotransport Gly, Cl-
and Na+ from the extracellular region to the cytosol. l11_glyt2 already
implements the SLC6A5 side (Q9Y345, three Na+ and one Cl- per glycine).
SLC6A9 (P48067, GlyT1) was absent, and it is not a copy of that carrier:
Roux & Supplisson, Neuron 2000;25:373-83 measured the two stoichiometries
side by side and report two Na+ per glycine for GlyT1 against three for
GlyT2 (rat clones in Xenopus oocytes, voltage clamp; borrowed to the human
orthologues here). Two Na+ leaves GlyT1 near its reversal point at
physiological gradients, so it can release glycine as well as take it up,
which is the distinct supported step this adds; GlyT2's extra sodium makes
its reversal effectively impossible, and l11_glyt2 accordingly has an
inward leg only.

What changes and what sees it. Both legs move between the same two pools
the other glycine components already use: the extracellular pool of
l03_grin1, which is the NMDA receptor co-agonist site's supply and the
bath GlyT2 draws, and the cytosolic glycine of l05_shmt1, which SHMT1 and
the other one-carbon steps spend. Uptake lowers co-agonist availability
while feeding SHMT1; reversal does the opposite, raising the co-agonist
pool at the cost of cytosolic glycine. Two Na+ and one Cl- move with each
glycine either way, so the sodium pump's load and the chloride pools of
l06_slc6a14 see the direction too, and the carrier is retained.

Quantities. Measured: the 2:1:1 Na+:Cl-:glycine stoichiometry and its
contrast with GlyT2 (Roux & Supplisson 2000, as above). Borrowed: the
20 micromolar per U bath scale and 1 U ion midpoints of SIT1 that
l11_glyt2 uses, so the two glycine carriers meet one bath on one scale;
GlyT1's apparent glycine affinity is in the same low micromolar range as
GlyT2's, so this reuses GlyT2's 0.52 U half-saturation rather than
inventing a separate number, and that is a borrowed value to replace when
a human GlyT1 Km is read off a primary assay; and the 10 T surface
lifetime. Assumed: the reverse leg at 0.2/T saturated, a fifth of the
forward 1/T, which marks that reversal is possible and slower without
claiming a measured ratio -- no reversal rate is used from that paper, and
this is the replaceable quantity here; symmetric mass action with the same
ion occupancy terms read from the opposite side; and a permissive, fixed
membrane potential, since no voltage is resolved in this cell, which is
what the fixed directional rates absorb. The carrier cohort starts at zero
like GlyT2's, so this is silent until a glial or neuronal cohort is
supplied, and the comparison it supports is uptake against reversal at
equal glycine. Implemented without execution on the illustrative U,T
scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_grin1 import glycine as outside
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlyT1(Component):
    source = (
        "P48067, R-HSA-444120. Two Na+ and one Cl- per glycine, measured "
        "for GlyT1 against three Na+ for GlyT2 by Roux & Supplisson, "
        "Neuron 2000;25:373-83 (rat clones, Xenopus oocytes, voltage "
        "clamp), borrowed to the human carrier. Both legs are written: "
        "with two Na+ the carrier sits near reversal at physiological "
        "gradients, so efflux is a real route, unlike for GlyT2. Borrow "
        "l11_glyt2's SIT1 bath scale, 1 U ion midpoints and 0.52 U "
        "glycine half-saturation; assume the reverse leg runs at 0.2/T "
        "saturated against the forward 1/T, which marks direction and "
        "not a measured ratio. Voltage is fixed and permissive, which "
        "the two rates absorb. No ATP is spent directly."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    cl_o: Stock = reads_amount(U)
    cl_i: Stock = reads_amount(U)
    forward = parameter(1 / T, nonnegative=True)
    backward = parameter(0.2 / T, nonnegative=True)
    half = parameter(0.52 * U, within=(0.001, 1000))
    _na_o = na_o / (na_o + 1 * U)
    _na_i = na_i / (na_i + 1 * U)
    _out = _na_o * _na_o * cl_o / (cl_o + 1 * U)
    _in = _na_i * _na_i * cl_i / (cl_i + 1 * U)
    uptake = cycle(rate=forward * carrier * bath / (bath + half) * _out,
                   per_cycle=[move(1, bath, internal), move(2, na_o, na_i),
                              move(1, cl_o, cl_i)],
                   publish_extent=True)
    reversal = cycle(rate=backward * carrier * internal / (internal + half) * _in,
                     per_cycle=[move(1, internal, bath), move(2, na_i, na_o),
                                move(1, cl_i, cl_o)],
                     publish_extent=True)


# Surface GlyT1 cohort. Both glycine pools are owned elsewhere: the bath by
# l03_grin1 and the cytosolic pool by l05_shmt1, as for GlyT2.
carrier = cell.stock(cytosol, "surface_slc6a9", U)
parts: tuple[Component, ...] = (
    GlyT1(carrier=carrier, bath=outside, internal=glycine, na_o=sodium_out,
          na_i=sodium_in, cl_o=chloride_out, cl_i=chloride_in).named("l08_glyt1_transport"),
    synthesis(carrier, 0 * U / T, source=(
        "Optional glial or neuronal GlyT1 cohort, zero by default as for "
        "GlyT2. No abundance accompanied the event.")),
    degradation(carrier, 0.1 / T, source="Borrow the SIT1 10 T surface lifetime l11_glyt2 uses."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
