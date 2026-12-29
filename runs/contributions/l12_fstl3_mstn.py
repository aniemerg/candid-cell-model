"""O95633 on O14793. FSTL3 holds mature myostatin off its receptors.

PMID 12194980 (Hill et al., J Biol Chem 2002;277:40735-40741, normal
mouse and human serum) is the record that carries this signed edge:
circulating myostatin is latent and bound to at least two proteins, its
own propeptide, which holds more than 70 percent of serum myostatin, and
FLRG, the product of the follistatin-related gene, now FSTL3.
Recombinant FLRG interacts directly with mature myostatin and inhibits
myostatin activity in a reporter assay. The second record on the edge,
PMID 23038772 (Judson et al., J Cell Sci 2012), is a Hippo-pathway study
of satellite-cell fate that mentions neither myostatin nor FSTL3, so it
contributes nothing here; a signed edge alone fixes no contact, context
or rate. The step is therefore sequestration of the mature ligand, not
an effect on its synthesis or on myoblast differentiation, which this
cell does not model.

The gap this fills. l01b_inhba_fstl3 added secreted FSTL3 as a carrier
for extracellular activin A beside FST288 and recorded, in its own
docstring, that FSTL3 binding of myostatin was left unresolved. The
mature myostatin dimer is already here, released from the latent complex
by BMP1-family proteases in l12_mstn, and l06_fst288 already wraps it
with FST288. This module adds the FSTL3 carrier for the same dimer, from
the same single external FSTL3 pool that serves activin A, so the two
ligands compete for one antagonist and the two antagonists compete for
one myostatin dimer.

What changes for a downstream partner of MSTN. A wrapped dimer cannot be
captured by the surface ActRIIB pairs of l12_mstn, so fewer
mstn_actriib complexes form, less ALK4 is recruited, less SMAD2 is
marked into the shared dual pool, and the ActRIIB pairs stay free for
the other ligands that draw on them, among them GDF11, activin E and the
BMP3 and endoglin routes. Capture destroys neither partner: the first
FSTL3 can leave again, and the dimer returns intact.

Values. Measured in the source: the direct FLRG-myostatin interaction
and the inhibition of myostatin activity in a reporter assay. Not in it:
any affinity, stoichiometry or rate, and no statement about receptor-site
coverage. Borrowed: the two-step 2:1 capture with full receptor-site
coverage comes from the FSTL3:activin A crystal structure (PMID
18768470) that l01b_inhba_fstl3 uses and from the myostatin:FST288
structure (PMC2738701) that l06_fst288 uses, so the geometry is
supported for each partner separately and transferred to this pair; the
1/(U T) per binding step and 0.5/T escape of the first FSTL3 are
l06_fst288's illustrative values, kept unchanged so the two carriers and
the two ligands stay comparable. Assumed: that FSTL3 neutralises
myostatin by occluding the receptor surfaces rather than by any other
route, which is the reading the reporter-assay inhibition supports but
does not prove. The propeptide-bound majority of serum myostatin is a
separate species already represented as the latent complex in l12_mstn
and is not re-counted here.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01b_inhba_fstl3 import Fstl3Capture, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mstn import ligand as myostatin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MyostatinWrap(Fstl3Capture):
    source = (
        "PMID 12194980 for the direct FLRG-myostatin contact and the "
        "inhibition of myostatin activity; direction only, no rate or "
        "stoichiometry. Keep the l06_fst288 values the activin FSTL3 "
        "route also keeps: 1/(U T) per binding step and 0.5/T escape "
        "of the first FSTL3. The 2:1 geometry with full receptor-site "
        "coverage is transferred from the FSTL3:activin A structure "
        "(PMID 18768470) and the myostatin:FST288 structure "
        "(PMC2738701); it is not measured for FSTL3 with myostatin."
    )


half = cell.stock(cytosol, "myostatin_one_fstl3", U)
wrapped = cell.stock(cytosol, "myostatin_two_fstl3", U)
parts: tuple[Component, ...] = (
    MyostatinWrap(antagonist=free, dimer=myostatin, half=half,
                  wrapped=wrapped).named("l12_fstl3_mstn_capture"),
    Access(pool=half).named("l12_myostatin_one_fstl3_access"),
)
# external_fstl3 keeps its one policy in l01b_inhba_fstl3 and the mature
# dimer keeps myostatin_extracellular_access in l06_fst288; neither is
# duplicated. Count one FSTL3 in the half complex and two in the wrapped
# one, each holding one myostatin dimer of two mature chains.
# Compare SMAD2 marking, free ActRIIB pairs and wrapped activin A across
# FSTL3 pulses at matched myostatin, with and without FST288.
start: dict[Stock, Quantity] = {half: 0 * U, wrapped: 0 * U}
