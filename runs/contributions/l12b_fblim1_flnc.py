"""Which step makes migfilin positive for filamin C: it brings it to the site.

Q8WUP2 (FBLIM1, migfilin) with Q14315 (FLNC). PMID 24165133 (Brahme
et al. 2013, J Biol Chem 288:35604-35616; in vitro binding and cells)
reports that migfilin's N-terminal region binds filamin while its
C-terminal tandem LIM domains bind kindlin and set focal adhesion
localization, that kindlin is needed for normal migfilin dynamics, and
that with the LIM region deleted the filamin-binding region alone
drives migfilin to actin-rich stress fibers. PMID 19074766 (Ithychanda
et al. 2009, J Biol Chem 284:4713-4722) reports that migfilin binds
the same filamin region that integrin beta cytoplasmic tails use, that
it dissociates filamin from integrin, and that this promotes talin
binding and integrin activation. The third record listed with this
relationship was not consulted, and nothing here rests on it.

So the positive step is recruitment, through two separate regions of
one adaptor: kindlin holds migfilin at the adhesion, and migfilin's
other end holds a filamin dimer there. Nothing in either record
changes filamin's own amount or its crosslinking chemistry, so neither
is touched here.

Already present, and what is distinct. l01_migfilin builds that
recruitment: a kindlin-positive beta1 site captures migfilin, and the
recruited adaptor then bridges a filamin dimer onto accessible
filament. But the dimer pool it uses is the one l01_flna fills from
FLNA chains, so the existing bridge is the FLNA bridge. This
relationship names FLNC, the muscle paralog, and the annotation's
context is sarcomere organization, where FLNC and not FLNA is the
filamin present. This module adds the paralog bridge: the same
recruited migfilin, the same accessible filament, and the mobile FLNC
dimer of l12_flnc in place of the FLNA dimer. The two bridges then
compete for one recruited migfilin pool, which is the comparison worth
running and which no single-paralog version can show. The transfer of
biochemistry measured largely on filamin generally to the FLNC
paralog is the assumption this rests on, and it is flagged rather than
hidden: the records do not name the repeat or the isoform.

What changes for a downstream partner. Every FLNC dimer held in this
bridge is one fewer mobile dimer for the calsarcin-2 partition of
l01_myoz1_flnc, the plectin and ankyrin-G route of l01_plec_ank3, the
Xin holding of l01b_xirp1_flnc, the chaperone-assisted route of
l02_hspb8_casa, FBXL22 tagging in l12_fbxl22, SYNPO2 in l12_synpo2 and
the dystrophin-glycoprotein reinforcement that l12_flnc itself builds.
That is the sarcomere consequence of the recruitment, reached through
pools the cell already has. Running the other way, each recruited
migfilin spent here is one fewer for the FLNA bridge, and the beta1
tail and kindlin it carries stay out of the ICAP-1 return that
l01_migfilin compares. The integrin-activation switch of PMID 19074766,
filamin leaving the beta tail so talin can bind, is not modeled: this
cell has no filamin contact with the beta1 tail to displace, so there
is nothing for migfilin to compete with, and inventing one would go
past both records.

Quantities offered and not used. The hepatocyte abundances supplied
with this relationship, FBLIM1 at 2.68e4 and FLNC at 1.2e5 copies per
cell (PMID 35579278), are not converted: no ploidy, volume or active
fraction is available to map them to U, they are liver values for a
muscle and adhesion mechanism, and both pools already have owners that
set their amounts. They are recorded here so the next author does not
have to find them again.

Units and provenance. Measured: the two-region architecture of
migfilin, the kindlin dependence of its localization and the
filamin-binding region's own targeting (PMID 24165133); the shared
filamin region and the dissociation of filamin from integrin (PMID
19074766). Borrowed: the 1/(U^2 T) bridge capture and 0.5/T release of
the l01_migfilin tether, so the FLNA and FLNC bridges meet the
recruited adaptor on the same terms and a revision there reaches both;
the allocation of recruited migfilin and of mobile FLNC stays with
l01_migfilin and l01_plec_ank3. Assumed: one FLNC dimer per recruited
migfilin, and one accessible filament contact per bridge, as in the
existing tether. No affinity, repeat assignment or force is claimed.

Illustrative comparison, not a prediction. With the kindlin-positive
beta1 and migfilin pulse of l01_migfilin, give mobile FLNC at 0 and
1 U and compare bridges of each kind, free recruited migfilin, mobile
FLNC and the calsarcin-2 and plectin partitions that lose it. Then
supply FLNA chains as well, so both paralogs compete for one adaptor.
Implemented and parse-checked only; not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_migfilin import recruited
from runs.contributions.l12_flnc import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MuscleFilaminBridge(Component):
    source = (
        "PMID 24165133 puts the filamin contact on migfilin's "
        "N-terminal region and the kindlin contact on its LIM domains, "
        "with no rate or affinity. Reuse the l01_migfilin tether "
        "scales, 1/(U^2 T) capture and 0.5/T release, with one FLNC "
        "dimer and one accessible filament contact per bridge, so this "
        "paralog bridge and the FLNA one differ only in which dimer "
        "they take. Dissociation returns both the adaptor state and "
        "the dimer whole. Written as its own component rather than by "
        "subclassing the l01_migfilin route, so that route keeps the "
        "single allocation policy over recruited migfilin. The "
        "filamin-binding region's own stress-fiber targeting, seen "
        "when the LIM domains are removed, is outside this kindlin-"
        "anchored cohort and is not modeled."
    )
    recruited: Stock = reads_amount(U)
    crosslinker: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    tether = cycle(rate=capture * recruited * crosslinker * polymer,
                   per_cycle=[spend(1, recruited), spend(1, crosslinker), form(1, bridge)],
                   publish_extent=True)
    detach = cycle(rate=release * bridge,
                   per_cycle=[spend(1, bridge), form(1, recruited), form(1, crosslinker)])


bridge = cell.stock(cytosol, "beta1_kindlin2_migfilin_flnc", U)
parts: tuple[Component, ...] = (
    # Recruited migfilin keeps the single policy l01_migfilin holds over it
    # and mobile FLNC the one l01_plec_ank3 holds; neither gets a second one
    # here, and neither gains a supply or loss. The bridge declared here has
    # one claim, its own release, so it needs none.
    MuscleFilaminBridge(recruited=recruited, crosslinker=dimer, polymer=filament,
                        bridge=bridge).named("l12b_migfilin_flnc_bridge"),
)
# Count one migfilin and one beta1:kindlin set in this bridge as in the FLNA
# one, and one FLNC dimer across its mobile pool, this bridge and the other
# muscle partners that hold it.
start: dict[Stock, Quantity] = {bridge: 0 * U}
