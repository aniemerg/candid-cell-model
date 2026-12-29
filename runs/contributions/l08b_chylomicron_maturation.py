"""R-HSA-174660. The C apolipoproteins cross from HDL to the new particle.

l08_hdl_apoc builds the reservoir side of this: free apoC-II and
lipid-free apoC-III partition on and off spherical HDL, and it cites the
same measurement this record does. What it does not do is hand them on.
The record is the transfer itself, nascent chylomicron plus loaded HDL
giving spherical HDL plus chylomicron, and nothing in the cell moved an
apolipoprotein from HDL to a triglyceride-rich particle.

Both particles are written on both sides of the record, so neither is
consumed: only the apolipoproteins move. That is how it is built here.
The secreted apoB48 particle pool of l06_apobr, which l11_sar1b fills
through SAR1B dispatch and l11_apoa4 expands, is read and retained, and
the apolipoprotein it gains is counted in its own pool. A mature
chylomicron is therefore the same particle with an activator on it, and
the matured fraction is that pool against the particle pool, not a
separate particle species. Several small apolipoproteins fit on one
particle, as l08_hdl_apoc assumes for HDL, so occupancy stays dilute
with no ceiling per particle.

Evidence by kind. Measured: PMID 4345202 (Havel et al. 1973, healthy men
after a fat meal) followed the C apolipoproteins and found the
lipoprotein lipase activator content of HDL fell by about half while
that of the triglyceride-rich lipoproteins roughly doubled, with whole
serum unchanged. That is this transfer, in people, and it is the
direction built here: HDL gives them up to the new particle and takes
them back. Borrowed: the form and both rates. The ReservoirPartition
component of l08_hdl_apoc is instantiated unchanged with the HDL-held
pool as the donor and the particle-held pool as the destination, so the
transfer keeps its 1/(U T) loading per unit particle and its 0.5/T
return, which came from the unit association and 2 T dwell of apoC-II on
LPL in l06_apoc2. No affinity or rate is carried over from Havel, whose
measurement is a redistribution over hours in blood, not a rate constant.
Assumed: that apoC-II and apoC-III move independently and at the same
scale, and that the particle is not altered otherwise.

What limits the step. Two things, and they are different in kind. The
particle is the substrate that sets the scale: with no secreted apoB48
particle there is no acceptor, and that pool is empty unless the
l11_sar1b dispatch, the l11_apoa4 expansion and their ER inputs are
supplied, so this step is conditional on the secretion scenario rather
than on any state of its own. The apolipoprotein is the partner that
runs out: the HDL-held pool is the only donor, and l08_hdl_apoc fills it
from the free pools, so a small reservoir caps the transfer however many
particles are offered. Those two held pools previously had a single draw
each and no allocation policy, so one is added for each at its
declaration in l08_hdl_apoc.

How it affects the next use of the product. Pulling apoC-II off HDL
lowers the reservoir, which l08_hdl_apoc then refills from the free
apoC-II pool, and that free pool is what licenses LPL in l06_apoc2. So
in this cell the transfer withdraws activator from LPL licensing and
triolein lipolysis falls. In the body it works the other way round: the
activator on the particle is what licenses LPL at that particle's
surface, which is why Havel's triglyceride-rich fraction gains it before
lipolysis. The difference is in the existing licensing form, which binds
free apoC-II to LPL and hydrolyses a bulk triolein pool with no particle
identity, not in this transfer. The fix is to let the particle-held pool
license LPL instead of the free pool, and this file provides the pool
that would do it; it does not change l06_apoc2, which owns licensing.
Until then, read the licensing consequence here as an artefact of that
form and the transfer itself as the measured step. ApoC-III on the
particle likewise leaves the SR-BI competition of l08_apoc3 through the
same reservoir.

ApoE. The record names it with the other two. This cell has no free or
HDL-held apoE pool, which l08_hdl_apoc states as an unknown rather than
a zero: apoE exists only on the remnant particles of l11_remnant, which
takes them up through LDLR with LDLRAP1 from the same secreted pool
without being gated on this step. So no apoE is transferred here and the
remnant route is unchanged. That is the one part of the record left out.

Not included. Lipolysis between maturation and the remnant, the size and
composition change that makes a remnant, and any apolipoprotein exchange
with VLDL. Counting: each apolipoprotein is conserved across its free,
HDL-held and particle-held pools plus its earlier bound forms, and no
particle is created or destroyed by this file.

Compare LPL licensing, triolein lipolysis and SR-BI occupancy at equal
offered HDL as the secreted particle pool varies, including zero, and at
fixed particles as the free apolipoprotein pools vary. Implemented, not
exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_apobr import outside as particles
from runs.contributions.l08_hdl_apoc import ReservoirPartition, held_c2, held_c3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


# Declared here with their starting amounts: the apolipoprotein carried on
# the secreted particle, labelled under the cytosol handle as the other
# extracellular pools in these files are. Both start empty, an unmatured
# particle pool in this scenario rather than an unknown.
on_particle_c2 = cell.stock(cytosol, "chylomicron_held_apoc2", U)
on_particle_c3 = cell.stock(cytosol, "chylomicron_held_apoc3", U)
parts: tuple[Component, ...] = (
    ReservoirPartition(apo=held_c2, particle=particles,
                       held=on_particle_c2).named("l08b_chylomicron_apoc2_transfer"),
    ReservoirPartition(apo=held_c3, particle=particles,
                       held=on_particle_c3).named("l08b_chylomicron_apoc3_transfer"),
)
start: dict[Stock, Quantity] = {on_particle_c2: 0 * U, on_particle_c3: 0 * U}
