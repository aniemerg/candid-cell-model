"""R-HSA-5358494. The first step of diphthamide synthesis, which the
cell's last step was waiting for.

l05_dph6 amidates diphthine-eEF2 to the mature factor and says it
holds the earlier processing implicit, so its pending pool has no
producer. This file supplies the first of those earlier steps: the
transfer that puts the 3-amino-3-carboxypropyl group on eEF2.

UniProt Q9BQC3, whose recommended name is 2-(3-amino-3-carboxypropyl)
histidine synthase subunit 2: DPH1 and DPH2 transfer a 3-amino-3-
carboxypropyl group from S-adenosyl-L-methionine to a histidine
residue, the first step of diphthamide biosynthesis, which occurs in
elongation factor 2 (PubMed 32576952, Hawer et al., Eur J Hum Genet
2020); DPH2 facilitates the reduction of the catalytic iron-sulfur
cluster of DPH1. Cofactor, by similarity to the yeast subunit
P32461: one [4Fe-4S] cluster per subunit. Subunit, also by
similarity: a complex of DPH1, DPH2, DPH3 and a NADH-dependent
reductase, with no stoichiometry given. Cytosol, by the entry's GO
line. The entry gives no catalytic activity comment, so the
by-product is not stated there; the cell's own tRNA transferase
l04_dtwd2 writes the same chemistry as consuming one SAM and
releasing one methylthioadenosine, and that accounting is reused.

What limits the step. First, the cluster: the complex is assembled
apo and takes two deliverable cytosolic [4Fe-4S], one per DPH1 and
DPH2 subunit, from the pool l03_cia_coupling makes, which CDKAL1
loading (l05_cdkal1), ACO1 maturation (l05_glrx3_aco1) and the
YAE1:LTO1 route to ABCE1 (l05_yae1) already draw on, so a cell short
of cluster assembly cannot modify its elongation factor either.
Second, SAM: this cell keeps one soluble SAM pool, the l07_kmt2a
stock that MAT2A fills, and the only other transferase of this exact
chemistry, DTWD2 on tRNA, draws on it too, so the two ACP transfers
compete and both add to the methylthioadenosine pool rather than the
SAH pool. Third, the nascent factor itself.

Where the product goes next: ACP-eEF2 is the substrate of the DPH5
methyltransferase, whose three methylations make the diphthine that
l05_dph6 amidates. DPH5 is not in this cell, so ACP-eEF2 stops here
and the gap between it and the diphthine pool is left open, not set
to zero. Naming it is the point: with DPH5 added, this route and
l05_dph6 close the whole path from a nascent factor to the mature one,
and the diphthamide-dependent steps of translation elongation become
conditional on cluster supply and SAM.

Cohort convention: the nascent and ACP pools start empty with no
supply, as l05_dph6 starts its pending pool, so l06_eef2 keeps its own
mature factor supply and the default cell is unchanged. Seed the
nascent pool in place of an equal amount of mature factor to run the
comparison.

Absorbed or unresolved: the complex is one stock, so DPH1, DPH2 and
DPH3 are not separately limiting and the entry's NADH-dependent
reductase is absorbed into the rate rather than debiting NADH, which
means the per-turnover reduction of the cluster is not counted. The
cluster is loaded once and retained, so cluster loss or repair during
turnover is not modeled and the complex does not re-consume clusters
per modification. Residue 715 is named by the event, not by the entry,
and no residue is resolved in the model. The SAM and
methylthioadenosine stocks drawn here are the cell's only ones and
are indexed to the nucleus, while the complex is cytosolic; that
compartment difference is absorbed on the rapid small-solute
exchange l10_mat2a already assumes, and a cytosolic SAM pool with
its own producer would replace it. Rates are borrowed: the
l04_dtwd2 ACP transfer scale and the l05_cdkal1 cluster encounter.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_dtwd2 import mta
from runs.contributions.l05_cdkal1 import donor as clusters
from runs.contributions.l07_kmt2a import sam
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ClusterAssembly(Component):
    source = (
        "UniProt Q9BQC3 cofactor note, one [4Fe-4S] per subunit, by "
        "similarity to P32461, so two per DPH1:DPH2:DPH3 complex. "
        "Borrow the l05_cdkal1 encounter of 1/(U T) per cluster at "
        "unit donor, loaded one slot at a time with the order "
        "unresolved. The cluster is retained once loaded; no cluster "
        "is returned when a loaded complex retires."
    )
    apo: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=binding * apo * cluster,
                  per_cycle=[move(1, apo, partial), spend(1, cluster)])
    second = cycle(rate=binding * partial * cluster,
                   per_cycle=[move(1, partial, holo), spend(1, cluster)],
                   publish_extent=True)


class AcpTransfer(Component):
    source = (
        "PubMed 32576952 for the transfer itself. Borrow the "
        "l04_dtwd2 aminocarboxypropyl scale, 1/(U² T) at unit enzyme "
        "and donor, the same chemistry on a protein acceptor instead "
        "of a tRNA, and its accounting of one SAM spent and one "
        "methylthioadenosine formed per transfer. The loaded complex "
        "is retained. Protons buffered, MTA salvage ignored as there. "
        "The NADH-dependent reduction of the cluster per turnover is "
        "absorbed into this rate."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    nascent: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * donor * nascent,
        per_cycle=[move(1, nascent, modified), spend(1, donor), form(1, spent)],
        publish_extent=True,
    )


apo, partial, holo = (
    cell.stock(cytosol, "dph1_dph2_dph3_" + label, U) for label in ("apo", "one_cluster", "holo")
)
nascent = cell.stock(cytosol, "nascent_unmodified_eef2", U)
modified = cell.stock(cytosol, "acp_eef2_his715", U)
parts: tuple[Component, ...] = (
    ClusterAssembly(apo=apo, partial=partial, holo=holo,
                    cluster=clusters).named("l05_dph_cluster_assembly"),
    AcpTransfer(enzyme=holo, donor=sam, spent=mta, nascent=nascent,
                modified=modified).named("l05_dph1_dph2_acp_transfer"),
    # Loading and loss draw on the apo and part-loaded complex. The
    # cluster pool keeps the one policy of l05_cdkal1, SAM the one of
    # l07_kmt2a, and MTA is only formed here and in l04_dtwd2.
    Access(pool=apo).named("l05_dph_apo_access"),
    Access(pool=partial).named("l05_dph_partial_access"),
    synthesis(apo, 0.02 * U / T, source=(
        "Assumed effective assembly of the apo complex, no "
        "Translation makes any subunit. A fifth of the 1 U reference "
        "enzyme, since two clusters must be found before it works."
    )),
    *(degradation(state, 0.1 / T, source=(
        "Assume a 10 T lifetime for every form of the complex, the "
        "cell's usual scale. Loaded clusters are not recovered."
    )) for state in (apo, partial, holo)),
)
# Nascent and modified factor start empty, as the diphthine pool of
# l05_dph6 does, so l06_eef2 keeps its own supply of mature factor.
start: dict[Stock, Quantity] = {apo: 0.2 * U, partial: 0 * U, holo: 0 * U,
                                nascent: 0 * U, modified: 0 * U}


# P13639, human EEF2. HPA hepatocyte RNA ENSG00000167658.
# Tiana et al., RNA 2020, PMID 32295863 reported 8.7 h for the
# normoxic human endothelial transcript population median. Borrow
# this as a proxy. The EEF2-specific half-life remains unknown.
# Each completion joins the unmodified pool. Separate existing
# maturation steps control the availability of functional eEF2.
# The reference supply described above remains in the default cell.
# With this pulse l06_eef2 excludes that direct mature input.
from runs import carrier_supply

expression_birth_eef2 = None
if "EEF2" in carrier_supply.PULSES:
    expression_birth_eef2 = carrier_supply.pulse(
        "EEF2", nascent, residues=858, ncpm=818.0,
        half_hours=8.7, endogenous=False,
        rapid_clearance=False,
    )
    parts = (*parts, *expression_birth_eef2.parts)
    start.update(expression_birth_eef2.start)
